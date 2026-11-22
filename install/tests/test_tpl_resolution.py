#!/usr/bin/env python3
"""Fast (no-compile) tests for install-moab.sh's TPL resolution.

Drives `install-moab.sh --print` over many combinations of per-TPL requests
(pre-installed root via flag or env var, --download-*, --without-*, default),
serial/parallel, autotools/cmake, the default-TPL flags (--with-e3sm-tpls,
--without-e3sm-tpls, --without-default-tpls) and --download-all, and
checks the emitted MOAB configure/cmake command against an independent model
of the resolution rules. Pre-installed roots are small fake install trees
(headers, libhdf5.settings, an nc-config stub) so nothing is compiled.

Also runs targeted scenario checks (precedence, aliases, keyword values,
relative paths, dependency errors, --print-spack-spec, --dry-run, ...).

Usage: test_tpl_resolution.py [--random N] [--seed S] [--jobs J] [--script PATH]
Exit status 0 iff every check passed.
"""
import argparse
import concurrent.futures as cf
import os
import random
import re
import shutil
import stat
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_SCRIPT = os.path.join(os.path.dirname(HERE), "install-moab.sh")

TPLS = ["eigen3", "hdf5", "pnetcdf", "netcdf", "metis", "parmetis", "zoltan", "tempestremap"]
E3SM_TPLS = {"eigen3", "pnetcdf", "zoltan", "tempestremap"}
STANDALONE_DEFAULTS = {"eigen3", "hdf5", "metis"}     # default (standalone) profile
DEFAULT_MODES = {  # mode -> (flag, default set under the standalone profile)
    "profile": (None, STANDALONE_DEFAULTS),
    "with_e3sm": ("--with-e3sm-tpls", STANDALONE_DEFAULTS | E3SM_TPLS),
    "without_e3sm": ("--without-e3sm-tpls", STANDALONE_DEFAULTS - E3SM_TPLS),
    "none": ("--without-default-tpls", set()),
}
NEEDS_MPI = {"pnetcdf", "parmetis", "zoltan"}
ENV_NAME = {  # canonical env var per TPL (aliases are tested separately)
    "eigen3": "EIGEN_ROOT", "hdf5": "HDF5_ROOT", "netcdf": "NETCDF_ROOT",
    "pnetcdf": "PNETCDF_ROOT", "metis": "METIS_ROOT", "parmetis": "PARMETIS_ROOT",
    "zoltan": "ZOLTAN_ROOT", "tempestremap": "TEMPESTREMAP_ROOT",
}
ENV_STEMS = ["EIGEN", "EIGEN3", "HDF5", "NETCDF", "NETCDF_C", "PNETCDF", "METIS", "PARMETIS",
             "ZOLTAN", "TEMPESTREMAP"]
ALL_ENV_NAMES = [f"{s}_{x}" for s in ENV_STEMS for x in ("PATH", "DIR", "ROOT")] + [
    "NETCDFROOT", "MPI_ROOT", "CC", "CXX", "FC", "F77", "E3SM_ROOT", "BUILD_SYSTEM"]
BAD_PATTERNS = [r"unbound variable", r"syntax error", r"command not found",
                r"bad substitution", r"No such file or directory", r"integer expression expected"]


class Error(Exception):
    pass


# --------------------------------------------------------------------------
# Fake install trees
# --------------------------------------------------------------------------
def touch(path, content=""):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(content)


def make_fakes(root):
    """Create fake TPL roots. Returns {key: path}."""
    f = {}

    def mk(key, headers, extra=None):
        d = os.path.join(root, key)
        for h in headers:
            touch(os.path.join(d, h), "/* fake */\n")
        os.makedirs(os.path.join(d, "lib"), exist_ok=True)
        if extra:
            extra(d)
        f[key] = d
        return d

    mk("eigen3", ["include/eigen3/Eigen/Dense"])
    mk("eigen3_flat", ["Eigen/Dense"])          # EIGEN_ROOT pointing at the include dir
    for par in ("par", "ser"):
        mk("hdf5_" + par, ["include/hdf5.h", "lib/cmake/hdf5/hdf5-config.cmake"], lambda d, par=par: touch(
            os.path.join(d, "lib/libhdf5.settings"),
            "\tParallel HDF5: %s\n\tExtra libraries: -lz -ldl -lm\n" % ("yes" if par == "par" else "no")))

    def ncconfig(d, par, hdf5):
        script = f"""#!/bin/sh
case "$1" in
  --all) printf '  --has-nc4   -> yes\\n  --has-parallel -> {"yes" if par else "no"}\\n' ;;
  --prefix) echo "{d}" ;;
  --libs) echo "-L{d}/lib -lnetcdf -L{hdf5}/lib -lhdf5_hl -lhdf5" ;;
  --cflags) echo "-I{d}/include -I{hdf5}/include" ;;
  --static) echo "" ;;
esac
"""
        p = os.path.join(d, "bin/nc-config")
        touch(p, script)
        os.chmod(p, os.stat(p).st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)

    for par in ("par", "ser"):
        h = f["hdf5_" + par]
        mk("netcdf_" + par, ["include/netcdf.h"], lambda d, par=par, h=h: ncconfig(d, par == "par", h))
    # a NetCDF whose HDF5 cannot be derived (nc-config without -I/-L to hdf5)
    def nc_noderive(d):
        p = os.path.join(d, "bin/nc-config")
        touch(p, "#!/bin/sh\ncase \"$1\" in --all) printf '  --has-nc4 -> yes\\n  --has-parallel -> yes\\n';; esac\n")
        os.chmod(p, 0o755)
    mk("netcdf_noderive", ["include/netcdf.h"], nc_noderive)
    # NetCDF without nc-config (Debian's libnetcdf-mpi-dev layout): facts come from netcdf_meta.h
    for par in ("par", "ser"):
        mk("netcdf_meta_" + par, ["include/netcdf.h"], lambda d, par=par: touch(
            os.path.join(d, "include/netcdf_meta.h"),
            "#define NC_HAS_NC4       1\n#define NC_HAS_PARALLEL4 %s\n#define NC_HAS_PARALLEL  %s\n"
            % (("1", "1") if par == "par" else ("0", "0"))))
    mk("pnetcdf", ["include/pnetcdf.h"])
    mk("metis", ["include/metis.h"])
    mk("parmetis", ["include/parmetis.h", "include/metis.h"])        # ships metis
    mk("parmetis_nometis", ["include/parmetis.h"])
    mk("zoltan", ["include/zoltan.h"])
    mk("tempestremap", ["include/TempestRemapAPI.h"])
    os.makedirs(os.path.join(root, "notatpl"), exist_ok=True)
    return f


def fake_path_for(tpl, serial, fakes, variant=None):
    if tpl == "hdf5":
        return fakes["hdf5_ser" if serial else "hdf5_par"]
    if tpl == "netcdf":
        return fakes[variant or ("netcdf_ser" if serial else "netcdf_par")]
    if tpl == "parmetis":
        return fakes[variant or "parmetis"]
    if tpl == "eigen3":
        return fakes[variant or "eigen3"]
    return fakes[tpl]


# --------------------------------------------------------------------------
# Independent model of the resolution rules
# --------------------------------------------------------------------------
def model(case, fakes, tpl_prefix):
    """Return ({tpl: (mode, root)}, error-substring-or-None)."""
    serial = case["serial"]
    res, explicit = {}, {}
    for t in TPLS:
        req = case["req"].get(t)  # None | ("path", p) | ("download",) | ("no",)
        explicit[t] = req is not None
        if req is None:
            if case["download_all"]:
                req = ("download",)
            elif t in DEFAULT_MODES[case["defaults"]][1]:
                req = ("download",)
            else:
                req = ("no",)
        if serial and t in NEEDS_MPI:
            req = ("no",)
        if req[0] == "no":
            res[t] = ("off", "")
        elif req[0] == "download":
            res[t] = ("build", os.path.join(tpl_prefix, t))
        else:
            res[t] = ("path", req[1])
    if res["tempestremap"][0] != "off" and res["eigen3"][0] == "off":
        if explicit["eigen3"]:
            return None, "requires Eigen3"
        res["eigen3"] = ("build", os.path.join(tpl_prefix, "eigen3"))
    if case["build_system"] == "cmake" and res["pnetcdf"][0] != "off" and res["netcdf"][0] == "off":
        if explicit["netcdf"]:
            return None, "needs NetCDF-C when PnetCDF is enabled"
        res["netcdf"] = ("build", os.path.join(tpl_prefix, "netcdf"))
    h5_soft = res["hdf5"][0] == "build" and not explicit["hdf5"]
    if res["netcdf"][0] != "off" and (res["hdf5"][0] == "off" or (res["netcdf"][0] == "path" and h5_soft)):
        if res["hdf5"][0] == "off" and explicit["hdf5"]:
            return None, "NetCDF-4 requires HDF5"
        if res["netcdf"][0] == "build":
            res["hdf5"] = ("build", os.path.join(tpl_prefix, "hdf5"))
        elif res["netcdf"][1] == fakes["netcdf_noderive"]:
            return None, "none could be derived from its nc-config"
        else:
            res["hdf5"] = ("path", fakes["hdf5_ser" if serial else "hdf5_par"])
    if res["parmetis"][0] != "off":
        if res["metis"][0] == "off" and explicit["metis"] and not (serial and "metis" in NEEDS_MPI):
            return None, "ParMETIS requires METIS"
        if res["parmetis"][0] == "build":
            if res["metis"][0] in ("off", "build"):
                res["metis"] = ("bundled", res["parmetis"][1])
        elif res["metis"][0] == "off" or (res["metis"][0] == "build" and not explicit["metis"]):
            if os.path.exists(os.path.join(res["parmetis"][1], "include/metis.h")):
                res["metis"] = ("path", res["parmetis"][1])
            else:
                res["metis"] = ("build", os.path.join(tpl_prefix, "metis"))
    return res, None


def eigen_inc(root):
    if os.path.exists(os.path.join(root, "include/eigen3/Eigen/Dense")) or not os.path.exists(root):
        return os.path.join(root, "include/eigen3")
    if os.path.exists(os.path.join(root, "Eigen/Dense")):
        return root
    return os.path.join(root, "include/eigen3")


EIGEN_OPT = "ENABLE_EIGEN"   # set in main() from the MOAB source under test


def eigen_option(src):
    """The Eigen option the MOAB source defines: ENABLE_EIGEN3 (older MOAB) or ENABLE_EIGEN."""
    try:
        txt = open(os.path.join(src, "CMakeLists.txt")).read()
    except OSError:
        return "ENABLE_EIGEN"
    return "ENABLE_EIGEN3" if re.search(r"^\s*option\s*\(\s*ENABLE_EIGEN3\s", txt, re.M) else "ENABLE_EIGEN"


def expected_flags(res, build_system):
    exp = []
    if build_system == "autotools":
        for t in ["hdf5", "netcdf", "pnetcdf", "metis", "parmetis", "zoltan", "tempestremap"]:
            mode, root = res[t]
            exp.append(f"--without-{t}" if mode == "off" else f"--with-{t}={root}")
        mode, root = res["eigen3"]
        exp.append("--without-eigen3" if mode == "off" else f"--with-eigen3={eigen_inc(root)}")
    else:
        dirvar = {"hdf5": "HDF5_ROOT", "netcdf": "NETCDF_DIR", "pnetcdf": "PNETCDF_DIR",
                  "metis": "METIS_DIR", "parmetis": "PARMETIS_DIR", "zoltan": "ZOLTAN_DIR",
                  "tempestremap": "TEMPESTREMAP_DIR"}
        for t, v in dirvar.items():
            mode, root = res[t]
            name = t.upper()
            if mode == "off":
                exp.append(f"-DENABLE_{name}=OFF")
            else:
                exp += [f"-DENABLE_{name}=ON", f"-D{v}={root}"]
        mode, root = res["eigen3"]
        if mode == "off":
            exp += [f"-D{EIGEN_OPT}=OFF"]
        elif EIGEN_OPT == "ENABLE_EIGEN3":
            exp += ["-DENABLE_EIGEN3=ON", f"-DEIGEN3_DIR={eigen_inc(root)}"]
        else:
            exp += ["-DENABLE_EIGEN=ON"]
    return exp


# --------------------------------------------------------------------------
# Running the script
# --------------------------------------------------------------------------
def base_env():
    env = {k: v for k, v in os.environ.items() if k not in ALL_ENV_NAMES}
    env["VERBOSE"] = "no"
    return env


def run_script(script, args, env, cwd):
    p = subprocess.run(["bash", script] + args, env=env, cwd=cwd,
                       stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, timeout=120)
    return p.returncode, p.stdout, p.stderr


def parse_print(stdout):
    # print_moab_command uses %q quoting; values here contain no specials
    toks = stdout.replace("\\\n", " ").split()
    return toks


def check_clean(stderr, ctx):
    for pat in BAD_PATTERNS:
        if re.search(pat, stderr):
            raise Error(f"{ctx}: shell-level error /{pat}/ in stderr:\n{stderr[-2000:]}")


def run_case(case, script, fakes, workroot):
    wd = tempfile.mkdtemp(dir=workroot)
    try:
        prefix = os.path.join(wd, "prefix")
        tpl_prefix = os.path.join(prefix, "tpls")
        args = ["--print", "--src-dir=" + case["src"], "--prefix=" + prefix,
                "--build-system=" + case["build_system"]]
        env = base_env()
        if case["serial"]:
            args.append("--serial-build")
        if DEFAULT_MODES[case["defaults"]][0]:
            args.append(DEFAULT_MODES[case["defaults"]][0])
        if case["download_all"]:
            args.append("--download-all")
        for t, req in case["req"].items():
            ch = case["channel"][t]
            if req[0] == "path":
                if ch == "flag":
                    style = case["flagstyle"][t]
                    args.append(f"--{t}-root={req[1]}" if style == "root" else f"--with-{t}={req[1]}")
                else:
                    env[ENV_NAME[t]] = req[1]
            elif req[0] == "download":
                if ch == "flag":
                    args.append(f"--download-{t}" if case["flagstyle"][t] == "root" else f"--with-{t}=download")
                else:
                    env[ENV_NAME[t]] = "download"
            else:
                if ch == "flag":
                    args.append(f"--without-{t}" if case["flagstyle"][t] == "root" else f"--with-{t}=no")
                else:
                    env[ENV_NAME[t]] = "no"
        res, err = model(case, fakes, tpl_prefix)
        rc, out, errout = run_script(script, args, env, wd)
        ctx = f"case {case['id']}: bash install-moab.sh {' '.join(args)}  env={ {k: env[k] for k in env if k in ALL_ENV_NAMES} }"
        check_clean(errout, ctx)
        if err:
            if rc == 0 or err not in errout:
                raise Error(f"{ctx}\n  expected failure containing '{err}', got rc={rc}\n{errout[-1500:]}")
            return
        if rc != 0:
            raise Error(f"{ctx}\n  expected success, got rc={rc}\n{errout[-1500:]}")
        toks = parse_print(out)
        for flag in expected_flags(res, case["build_system"]):
            if flag not in toks:
                raise Error(f"{ctx}\n  missing '{flag}' in:\n{out}\n  model={res}")
        if case["build_system"] == "autotools":
            has_mpi = any(t == "--with-mpi" or t.startswith("--with-mpi=") for t in toks)
            if has_mpi == case["serial"] or "--without-mpi" in toks:
                raise Error(f"{ctx}\n  wrong MPI flag for serial={case['serial']}")
        if case["build_system"] == "cmake":
            want = "-DENABLE_MPI=OFF" if case["serial"] else "-DENABLE_MPI=ON"
            if want not in toks:
                raise Error(f"{ctx}\n  missing {want}")
    finally:
        shutil.rmtree(wd, ignore_errors=True)


def random_case(rng, i, fakes, src):
    serial = rng.random() < 0.35
    case = {"id": f"R{i}", "serial": serial, "build_system": rng.choice(["autotools", "cmake"]),
            "defaults": rng.choice(list(DEFAULT_MODES)), "download_all": rng.random() < 0.2,
            "req": {}, "channel": {}, "flagstyle": {}, "src": src}
    for t in TPLS:
        r = rng.random()
        if r < 0.35:
            continue                               # default
        elif r < 0.6:
            variant = None
            if t == "netcdf":
                # netcdf_noderive's nc-config claims parallel I/O: parallel cases only
                variant = rng.choice(["netcdf_ser"] if serial else ["netcdf_par", "netcdf_noderive"])
            if t == "parmetis":
                variant = rng.choice(["parmetis", "parmetis_nometis"])
            if t == "eigen3":
                variant = rng.choice(["eigen3", "eigen3_flat"])
            case["req"][t] = ("path", fake_path_for(t, serial, fakes, variant))
        elif r < 0.82:
            case["req"][t] = ("download",)
        else:
            case["req"][t] = ("no",)
        case["channel"][t] = rng.choice(["flag", "env"])
        case["flagstyle"][t] = rng.choice(["root", "with"])
    return case


def exhaustive_single_cases(fakes, src):
    """Every TPL x every request kind x serial/parallel x build system."""
    cases, n = [], 0
    for serial in (False, True):
        for bs in ("autotools", "cmake"):
            for dmode in ("profile", "none"):
                for t in TPLS:
                    for kind in ("path", "download", "no"):
                        for ch in ("flag", "env"):
                            req = ("path", fake_path_for(t, serial, fakes)) if kind == "path" else (kind,)
                            cases.append({"id": f"S{n}", "serial": serial, "build_system": bs,
                                          "defaults": dmode, "download_all": False,
                                          "req": {t: req}, "channel": {t: ch}, "flagstyle": {t: "root"},
                                          "src": src})
                            n += 1
    return cases


# --------------------------------------------------------------------------
# Targeted scenarios
# --------------------------------------------------------------------------
def scenarios(script, fakes, src, workroot):
    """Each scenario: (name, args, env-additions, expect_rc_zero, [stdout must contain],
    [stderr must contain], [stdout must NOT contain], [stderr must NOT contain])."""
    F = fakes
    S = []

    def add(name, args, env=None, ok=True, out_has=(), err_has=(), out_not=(), err_not=()):
        S.append((name, args, env or {}, ok, list(out_has), list(err_has), list(out_not), list(err_not)))

    # The build system itself: CMake is the default, autotools is deprecated.
    D = ["--print", "--src-dir=" + src]
    add("default build system is cmake", D, out_has=["cmake -S", "-DENABLE_MPI=ON"], out_not=["/configure"])
    add("default (cmake) standalone TPLs = HDF5, METIS, Eigen3; the rest off", D,
        out_has=["-DENABLE_HDF5=ON", "/tpls/hdf5", "-DENABLE_METIS=ON", "/tpls/metis", "-DENABLE_EIGEN=ON",
                 "/tpls/eigen3", "-DENABLE_PNETCDF=OFF", "-DENABLE_NETCDF=OFF", "-DENABLE_ZOLTAN=OFF",
                 "-DENABLE_TEMPESTREMAP=OFF", "-DENABLE_PARMETIS=OFF"])
    add("default cmake build does not warn about autotools", D, out_has=["cmake -S"],
        err_not=["deprecated"])
    add("--autotools warns that autotools is deprecated", D + ["--autotools"],
        out_has=["/configure"], err_has=["autotools build of MOAB is deprecated"])
    add("BUILD_SYSTEM=autotools env still selects autotools", D, {"BUILD_SYSTEM": "autotools"},
        out_has=["/configure"], out_not=["cmake -S"], err_has=["deprecated"])

    # TPL resolution is the same for both build systems; these scenarios read it
    # from the autotools configure flags (--with-<tpl>=PATH / --without-<tpl>).
    P = ["--print", "--src-dir=" + src, "--autotools"]
    add("default (standalone) = HDF5, METIS, Eigen3 built; the rest off", P,
        out_has=["/tpls/hdf5", "/tpls/metis", "/tpls/eigen3", "--without-pnetcdf", "--without-zoltan",
                 "--without-tempestremap", "--without-netcdf", "--without-parmetis"])
    add("--with-e3sm-tpls adds Eigen3/PnetCDF/Zoltan/TempestRemap", P + ["--with-e3sm-tpls"],
        out_has=["/tpls/hdf5", "/tpls/metis", "/tpls/pnetcdf", "/tpls/zoltan", "/tpls/tempestremap"])
    add("--without-e3sm-tpls drops Eigen3 from the standalone defaults", P + ["--without-e3sm-tpls"],
        out_has=["/tpls/hdf5", "/tpls/metis", "--without-eigen3", "--without-tempestremap"])
    add("default TPLs are labeled by profile", ["--dry-run", "--verbose", "--src-dir=" + src],
        err_has=["[default (standalone profile)]"])
    add("cli beats env", P + ["--hdf5-root=" + F["hdf5_par"]], {"HDF5_ROOT": F["hdf5_ser"]},
        out_has=["--with-hdf5=" + F["hdf5_par"]])
    add("env keyword download", P, {"HDF5_ROOT": "download"}, out_has=["/tpls/hdf5"])
    add("env keyword no for e3sm tpl", P, {"ZOLTAN_ROOT": "no"}, out_has=["--without-zoltan"])
    add("legacy alias PNETCDF_PATH", P, {"PNETCDF_PATH": F["pnetcdf"]}, out_has=["--with-pnetcdf=" + F["pnetcdf"]])
    add("legacy alias NETCDF_C_PATH + derived hdf5", P, {"NETCDF_C_PATH": F["netcdf_par"]},
        out_has=["--with-netcdf=" + F["netcdf_par"], "--with-hdf5=" + F["hdf5_par"]])
    add("NETCDF_C_PATH (a *_PATH) overrides NETCDF_ROOT, warns", P,
        {"NETCDF_ROOT": F["netcdf_noderive"], "NETCDF_C_PATH": F["netcdf_par"], "HDF5_ROOT": F["hdf5_par"]},
        out_has=["--with-netcdf=" + F["netcdf_par"]], err_has=["$NETCDF_C_PATH=" + F["netcdf_par"] + " overrides $NETCDF_ROOT"])
    add("*_PATH > *_DIR > *_ROOT", P,
        {"METIS_ROOT": "/nonexistent/r", "METIS_DIR": "/nonexistent/d", "METIS_PATH": F["metis"]},
        out_has=["--with-metis=" + F["metis"]], err_has=["$METIS_PATH=" + F["metis"] + " overrides $METIS_DIR"])
    add("*_DIR > *_ROOT", P, {"ZOLTAN_ROOT": "/nonexistent/r", "ZOLTAN_DIR": F["zoltan"]},
        out_has=["--with-zoltan=" + F["zoltan"]])
    add("--<tpl>-root beats every env name", P + ["--hdf5-root=" + F["hdf5_par"]],
        {"HDF5_PATH": "/nonexistent/p", "HDF5_DIR": "/nonexistent/d", "HDF5_ROOT": "/nonexistent/r"},
        out_has=["--with-hdf5=" + F["hdf5_par"]])
    add("*_DIR at a CMake config dir maps to its prefix", P,
        {"HDF5_DIR": os.path.join(F["hdf5_par"], "lib/cmake/hdf5")},
        out_has=["--with-hdf5=" + F["hdf5_par"]], err_has=["using its prefix " + F["hdf5_par"]])
    add("*_DIR at a lib dir maps to its prefix", P, {"PNETCDF_DIR": os.path.join(F["pnetcdf"], "lib")},
        out_has=["--with-pnetcdf=" + F["pnetcdf"]])
    add("--cmake shortcut", P + ["--cmake"], out_has=["-DENABLE_MPI=ON", "cmake -S"])
    add("--autotools shortcut beats BUILD_SYSTEM env", P + ["--autotools"], {"BUILD_SYSTEM": "cmake"},
        out_has=["/configure"], out_not=["cmake -S"])
    add("EIGEN3_ROOT alias, include-dir layout", P, {"EIGEN3_ROOT": F["eigen3_flat"]},
        out_has=["--with-eigen3=" + F["eigen3_flat"]])
    add("bare --with-hdf5 uses env path", P + ["--with-hdf5"], {"HDF5_ROOT": F["hdf5_par"]},
        out_has=["--with-hdf5=" + F["hdf5_par"]])
    add("bare --with-hdf5 builds without env", P + ["--with-hdf5"], out_has=["/tpls/hdf5"])
    add("relative path resolved", P + ["--metis-root=fakes/metis"], out_has=["--with-metis=" + F["metis"]])
    add("trailing slash stripped", P + ["--metis-root=" + F["metis"] + "/"], out_has=["--with-metis=" + F["metis"]])
    add("serial ignores PNETCDF_ROOT with warning", P + ["--serial-build"], {"PNETCDF_ROOT": F["pnetcdf"]},
        out_has=["--without-pnetcdf", "--without-zoltan"], out_not=["--with-mpi", "--without-mpi"], err_has=["requires MPI"])
    add("serial explicit --download-parmetis warns, metis kept", P + ["--serial-build", "--download-parmetis", "--download-metis"],
        out_has=["--without-parmetis", "/tpls/metis"], err_has=["requires MPI"])
    add("serial uses non-MPI compilers", P + ["--serial-build"], out_not=["mpicc"])
    add("parallel hdf5 rejected under serial", P + ["--serial-build", "--hdf5-root=" + F["hdf5_par"]], ok=False,
        err_has=["is a parallel HDF5 build"])
    add("serial hdf5 rejected under parallel", P + ["--hdf5-root=" + F["hdf5_ser"]], ok=False,
        err_has=["is a serial HDF5 build"])
    add("serial netcdf rejected under parallel", P + ["--netcdf-root=" + F["netcdf_ser"], "--hdf5-root=" + F["hdf5_par"]],
        ok=False, err_has=["does not support parallel I/O"])
    add("tempestremap without eigen is an error", P + ["--download-tempestremap", "--without-eigen3"], ok=False,
        err_has=["requires Eigen3"])
    add("no tempestremap allows no eigen", P + ["--without-eigen3", "--without-tempestremap"],
        out_has=["--without-eigen3", "--without-tempestremap"])
    add("netcdf download pulls hdf5", P + ["--download-netcdf"], out_has=["/tpls/netcdf", "/tpls/hdf5"])
    add("netcdf download with user hdf5", P + ["--download-netcdf", "--hdf5-root=" + F["hdf5_par"]],
        out_has=["/tpls/netcdf", "--with-hdf5=" + F["hdf5_par"]])
    add("netcdf with hdf5 disabled is an error", P + ["--download-netcdf", "--without-hdf5"], ok=False,
        err_has=["NetCDF-4 requires HDF5"])
    add("netcdf without nc-config: parallel netcdf_meta.h accepted",
        P + ["--netcdf-root=" + F["netcdf_meta_par"], "--hdf5-root=" + F["hdf5_par"]],
        out_has=["--with-netcdf=" + F["netcdf_meta_par"]], err_has=["(netcdf_meta.h)"])
    add("netcdf without nc-config: serial netcdf_meta.h rejected in parallel mode",
        P + ["--netcdf-root=" + F["netcdf_meta_ser"], "--hdf5-root=" + F["hdf5_par"]], ok=False,
        err_has=["NC_HAS_PARALLEL != 1"])
    add("netcdf without nc-config: serial netcdf_meta.h accepted under --serial-build",
        P + ["--serial-build", "--netcdf-root=" + F["netcdf_meta_ser"], "--hdf5-root=" + F["hdf5_ser"]],
        out_has=["--with-netcdf=" + F["netcdf_meta_ser"]])
    add("netcdf path, underivable hdf5 is an error", P + ["--netcdf-root=" + F["netcdf_noderive"]], ok=False,
        err_has=["--hdf5-root=PATH"])
    add("parmetis download bundles metis", P + ["--download-parmetis"],
        out_has=["--with-parmetis=", "--with-metis="], out_not=["/tpls/metis"])
    add("parmetis path provides metis", P + ["--parmetis-root=" + F["parmetis"]],
        out_has=["--with-metis=" + F["parmetis"]])
    add("parmetis path w/o metis builds metis", P + ["--without-default-tpls", "--parmetis-root=" + F["parmetis_nometis"]],
        out_has=["/tpls/metis"], err_has=["building METIS"])
    add("parmetis path w/o metis keeps the default-built METIS", P + ["--parmetis-root=" + F["parmetis_nometis"]],
        out_has=["/tpls/metis"], err_has=["built by default"])
    add("user NetCDF overrides the default-built HDF5 with its own", P + ["--netcdf-root=" + F["netcdf_par"]],
        out_has=["--with-hdf5=" + F["hdf5_par"]], out_not=["/tpls/hdf5"])
    add("parmetis with metis disabled is an error", P + ["--download-parmetis", "--without-metis"], ok=False,
        err_has=["ParMETIS requires METIS"])
    add("--without-default-tpls -> bare MOAB", P + ["--without-default-tpls"],
        out_has=["--without-pnetcdf", "--without-zoltan", "--without-tempestremap", "--without-eigen3",
                 "--without-hdf5", "--without-netcdf", "--without-metis", "--without-parmetis"])
    add("download-all parallel", P + ["--download-all"],
        out_has=["/tpls/hdf5", "/tpls/netcdf", "/tpls/pnetcdf", "/tpls/parmetis", "/tpls/zoltan"])
    add("download-all serial", P + ["--download-all", "--serial-build"],
        out_has=["/tpls/hdf5", "/tpls/netcdf", "/tpls/metis", "--without-parmetis", "--without-zoltan"])
    add("download-all respects --without", P + ["--download-all", "--without-hdf5", "--without-netcdf"],
        out_has=["--without-hdf5", "--without-netcdf"])
    add("managed dir stays managed", P + ["--prefix=/tmp/xp"], {"ZOLTAN_ROOT": "/tmp/xp/tpls/zoltan"},
        out_has=["--with-zoltan=/tmp/xp/tpls/zoltan"])
    add("nonexistent root warns in --print", P + ["--hdf5-root=/nonexistent/hdf5"], err_has=["does not exist"])
    add("non-TPL dir warns in --print", P + ["--zoltan-root=" + os.path.join(workroot, "fakes/notatpl")],
        err_has=["has none of"])
    add("nonexistent root fails a real run", ["--src-dir=" + src, "--hdf5-root=/nonexistent/hdf5", "--skip-mpi-validation"],
        ok=False, err_has=["does not exist"])
    add("bogus root fails a real run", ["--src-dir=" + src, "--zoltan-root=" + os.path.join(workroot, "fakes/notatpl")],
        ok=False, err_has=["does not look like a Zoltan install"])
    add("unknown TPL flag", P + ["--download-foo"], ok=False, err_has=["unknown TPL 'foo'"])
    add("unknown option still rejected", P + ["--bogus"], ok=False, err_has=["unknown option"])
    add("empty root flag ignored", P + ["--hdf5-root="], out_has=["/tpls/hdf5"], err_has=["empty value ignored"])
    add("space-separated root flag", P + ["--metis-root", F["metis"]], out_has=["--with-metis=" + F["metis"]])
    add("aliases eigen / netcdf-c / parallel-netcdf", P + ["--download-eigen", "--with-netcdf-c=download", "--without-parallel-netcdf"],
        out_has=["/tpls/eigen3/include/eigen3", "/tpls/netcdf", "--without-pnetcdf"])
    add("cmake: full download", P + ["--build-system=cmake", "--download-all"],
        out_has=["-DENABLE_HDF5=ON", "-DENABLE_NETCDF=ON", "-DENABLE_PNETCDF=ON", "-DENABLE_METIS=ON",
                 "-DENABLE_PARMETIS=ON", "-DENABLE_ZOLTAN=ON", "-DENABLE_TEMPESTREMAP=ON", f"-D{EIGEN_OPT}=ON"],
        out_not=["-DENABLE_EIGEN3=ON" if EIGEN_OPT == "ENABLE_EIGEN" else "-DENABLE_EIGEN=ON"])
    add("cmake: shared adds install rpath", P + ["--build-system=cmake", "--shared"],
        out_has=["-DCMAKE_INSTALL_RPATH_USE_LINK_PATH=ON"])
    add("spack spec (full)", ["--print-spack-spec", "--src-dir=" + src, "--download-all"],
        out_has=["moab@master +mpi +hdf5 +netcdf +pnetcdf +zoltan +eigen +metis +parmetis +tempest", "^hdf5+mpi"],
        out_not=["+tempestremap", "parallel-netcdf +", "tempest-remap"])
    # Only autotools leaves NetCDF out next to PnetCDF; the CMake build pulls NetCDF-C in.
    add("spack spec: no +tempest without NetCDF (Spack's moab requires +hdf5 +netcdf)",
        ["--print-spack-spec", "--src-dir=" + src, "--with-e3sm-tpls", "--autotools"],
        out_has=["~netcdf", "NOTE: TempestRemap left out"], out_not=["~parmetis +tempest"])
    add("default cmake + --with-e3sm-tpls pulls in NetCDF-C next to PnetCDF",
        ["--print", "--src-dir=" + src, "--with-e3sm-tpls"],
        out_has=["-DENABLE_PNETCDF=ON", "-DENABLE_NETCDF=ON", "/tpls/netcdf"],
        err_has=["needs NetCDF-C alongside PnetCDF"])
    add("spack spec (bare serial)", ["--print-spack-spec", "--src-dir=" + src, "--serial-build", "--without-default-tpls"],
        out_has=["~mpi"], out_not=["+zoltan", "    ^", "    %\n"])
    add("dry-run lists every TPL", ["--dry-run", "--verbose", "--src-dir=" + src, "--download-all"],
        err_has=["WILL BUILD HDF5", "WILL BUILD NetCDF-C", "WILL BUILD ParMETIS", "provided by the ParMETIS build"])
    add("list-machines", ["--list-machines"], out_has=["Registered machines"])
    add("self-check", ["--self-check"])
    add("help", ["--help"], out_has=["--download-<tpl>", "<STEM>_PATH, <STEM>_DIR, <STEM>_ROOT", "--autotools, --cmake"])
    return S


def run_scenario(sc, script, workroot):
    name, args, envadd, ok, out_has, err_has, out_not, err_not = sc
    env = base_env()
    env.update(envadd)
    rc, out, err = run_script(script, args, env, workroot)
    ctx = f"scenario '{name}': {' '.join(args)} env={envadd}"
    check_clean(err.replace("/nonexistent/hdf5 (", ""), ctx)
    if ok and rc != 0:
        raise Error(f"{ctx}\n  expected rc=0, got {rc}\n{err[-1500:]}")
    if not ok and rc == 0:
        raise Error(f"{ctx}\n  expected failure, got rc=0\n{out[-800:]}")
    for s in out_has:
        if s not in out:
            raise Error(f"{ctx}\n  stdout lacks '{s}':\n{out[-1500:]}\n{err[-800:]}")
    for s in err_has:
        if s not in err:
            raise Error(f"{ctx}\n  stderr lacks '{s}':\n{err[-1500:]}")
    for s in out_not:
        if s in out:
            raise Error(f"{ctx}\n  stdout unexpectedly contains '{s}':\n{out[-1500:]}")
    for s in err_not:
        if s in err:
            raise Error(f"{ctx}\n  stderr unexpectedly contains '{s}':\n{err[-1500:]}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--script", default=DEFAULT_SCRIPT)
    ap.add_argument("--random", type=int, default=300)
    ap.add_argument("--seed", type=int, default=12345)
    ap.add_argument("--jobs", type=int, default=os.cpu_count() or 4)
    ap.add_argument("--src", default=None, help="MOAB source dir with configure + CMakeLists.txt "
                    "(default: the checkout containing this script)")
    a = ap.parse_args()
    script = os.path.abspath(a.script)
    src = a.src or os.path.dirname(os.path.dirname(script))
    global EIGEN_OPT
    EIGEN_OPT = eigen_option(src)
    for need in ("CMakeLists.txt",):
        if not os.path.exists(os.path.join(src, need)):
            sys.exit(f"--src {src} lacks {need}")
    if not os.path.exists(os.path.join(src, "configure")):
        # --print/--dry-run never run configure, but prepare checks don't run either;
        # nothing needed.
        pass

    workroot = tempfile.mkdtemp(prefix="tpl-resolution-")
    fakes = make_fakes(os.path.join(workroot, "fakes"))
    rng = random.Random(a.seed)
    cases = exhaustive_single_cases(fakes, src) + [random_case(rng, i, fakes, src) for i in range(a.random)]
    scs = scenarios(script, fakes, src, workroot)

    failures = []
    with cf.ThreadPoolExecutor(max_workers=a.jobs) as ex:
        futs = {ex.submit(run_case, c, script, fakes, workroot): c["id"] for c in cases}
        futs.update({ex.submit(run_scenario, s, script, workroot): "scenario:" + s[0] for s in scs})
        for fut in cf.as_completed(futs):
            try:
                fut.result()
            except Error as e:
                failures.append(str(e))
            except Exception as e:  # noqa: BLE001
                failures.append(f"{futs[fut]}: harness exception {e!r}")
    total = len(cases) + len(scs)
    for f in failures[:25]:
        print("FAIL:", f, "\n", file=sys.stderr)
    print(f"{total - len(failures)}/{total} checks passed "
          f"({len(cases)} combination cases, {len(scs)} scenarios; seed={a.seed})")
    shutil.rmtree(workroot, ignore_errors=True)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
