#!/usr/bin/env python3
"""Tests for --machine=auto / generic-machine fallback in install-moab.sh.

Regression target: `--profile=e3sm --machine=auto` on a host that matches no
curated registry entry used to die with "requires a known machine", without
ever looking at E3SM's config_machines.xml and without probing for reusable
local TPLs. The expected behaviour now:

  1. curated match wins (unchanged);
  2. else the host is matched against config_machines.xml (MACH name,
     NODENAME_REGEX, $MACH, then OS: the unique Darwin entry, or
     linux-generic);
  3. if that entry is "generic" (no <modules> block -- e.g. mac,
     linux-generic), the e3sm env tier is skipped, a usable explicit
     configuration is suggested, and local TPLs (PATH tools, well-known
     prefixes) are probed and reused instead of dying;
  4. an explicitly named unknown machine still fails.

No network: MOAB_NO_E3SM_XML_FETCH=yes in every case, and fake TPL roots /
tool stubs (nc-config, h5cc, uname) shadow the real ones on PATH. Fake
HDF5/NetCDF are parallel builds, matching the parallel default here.
"""
import os
import shutil
import stat
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(os.path.dirname(HERE), "install-moab.sh")
SRC = os.path.dirname(os.path.dirname(SCRIPT))

TPL_ENV_NAMES = [f"{s}_{x}" for s in
                 ("EIGEN", "EIGEN3", "HDF5", "NETCDF", "NETCDF_C", "PNETCDF",
                  "METIS", "PARMETIS", "ZOLTAN", "TEMPESTREMAP")
                 for x in ("PATH", "DIR", "ROOT")] + \
                ["NETCDFROOT", "MPI_ROOT", "E3SM_ROOT", "E3SM_XML", "MACH",
                 "MACHINE_NAME", "COMPILER_FAMILY", "CC", "CXX", "FC", "F77",
                 "QUERY_MACHINE_ENV_DIR", "LMOD_SYSTEM_NAME", "NERSC_HOST"]


def touch(path, content="", executable=False):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(content)
    if executable:
        os.chmod(path, os.stat(path).st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)


def make_fakes(root):
    """Parallel fake HDF5 + NetCDF-C (with working nc-config), a stub
    bin dir (h5cc, nc-config, uname) and a fake E3SM checkout."""
    f = {"root": root}
    hdf5 = os.path.join(root, "hdf5")
    touch(os.path.join(hdf5, "include/hdf5.h"), "/* fake */\n")
    touch(os.path.join(hdf5, "lib/libhdf5.settings"),
          "\tParallel HDF5: yes\n")
    touch(os.path.join(hdf5, "bin/h5cc"), "#!/bin/sh\nexit 0\n", executable=True)
    f["hdf5"] = hdf5

    netcdf = os.path.join(root, "netcdf")
    touch(os.path.join(netcdf, "include/netcdf.h"), "/* fake */\n")
    touch(os.path.join(netcdf, "bin/nc-config"), f"""#!/bin/sh
case "$1" in
  --all) printf '  --has-nc4   -> yes\\n  --has-parallel -> yes\\n' ;;
  --prefix) echo "{netcdf}" ;;
  --libs) echo "-L{netcdf}/lib -lnetcdf -L{hdf5}/lib -lhdf5_hl -lhdf5" ;;
  --cflags) echo "-I{netcdf}/include -I{hdf5}/include" ;;
  --static) echo "" ;;
esac
""", executable=True)
    f["netcdf"] = netcdf

    bindir = os.path.join(root, "bin")
    touch(os.path.join(bindir, "uname"), """#!/bin/sh
case "$*" in
  "-s") echo "${FAKE_UNAME_S:-Linux}" ;;
  "-m") echo "${FAKE_UNAME_M:-x86_64}" ;;
  "-n") echo "${HOSTNAME:-fakehost}" ;;
  *) echo "${FAKE_UNAME_S:-Linux} ${HOSTNAME:-fakehost} 0" ;;
esac
""", executable=True)
    f["bindir"] = bindir

    e3sm = os.path.join(root, "e3sm")
    f["e3sm"] = e3sm
    xml_dir = os.path.join(e3sm, "cime_config", "machines")
    touch(os.path.join(xml_dir, "config_machines.xml"), FAKE_XML_GENERIC)
    touch(os.path.join(xml_dir, "config_machines_modules.xml"), FAKE_XML_WITH_MODULES)
    f["xml_generic"] = os.path.join(xml_dir, "config_machines.xml")
    f["xml_modules"] = os.path.join(xml_dir, "config_machines_modules.xml")
    # A second checkout whose config_machines.xml carries a <modules> block.
    e3sm2 = os.path.join(root, "e3sm2")
    xml2 = os.path.join(e3sm2, "cime_config", "machines")
    touch(os.path.join(xml2, "config_machines.xml"), FAKE_XML_WITH_MODULES)
    f["e3sm_modules"] = e3sm2
    return f


FAKE_XML_GENERIC = """<?xml version="1.0"?>
<config_machines>
  <machine MACH="fakebox">
    <DESC>Fake generic box</DESC>
    <NODENAME_REGEX>fakebox.*</NODENAME_REGEX>
    <OS>Linux</OS>
    <COMPILERS>gnu</COMPILERS>
    <MPILIBS>openmpi</MPILIBS>
  </machine>
  <machine MACH="mac">
    <DESC>Mac OS/X workstation or laptop</DESC>
    <OS>Darwin</OS>
    <COMPILERS>gnu</COMPILERS>
    <MPILIBS>openmpi,mpich</MPILIBS>
  </machine>
</config_machines>
"""

FAKE_XML_WITH_MODULES = """<?xml version="1.0"?>
<config_machines>
  <machine MACH="fakebox">
    <DESC>Fake box with modules</DESC>
    <NODENAME_REGEX>fakebox.*</NODENAME_REGEX>
    <OS>Linux</OS>
    <COMPILERS>gnu</COMPILERS>
    <MPILIBS>openmpi</MPILIBS>
    <module_system>
      <modules>
        <command name="load">fakemod</command>
      </modules>
    </module_system>
  </machine>
</config_machines>
"""


def base_env(fakes, extra=None):
    env = {k: v for k, v in os.environ.items()
           if k not in TPL_ENV_NAMES and not k.startswith("FAKE_UNAME")}
    env["MOAB_NO_E3SM_XML_FETCH"] = "yes"   # never touch the network
    env["VERBOSE"] = "no"
    env["HOSTNAME"] = "mysteryhost"
    # Stubs first: h5cc/nc-config from the fake installs, uname stub.
    env["PATH"] = os.pathsep.join(
        [os.path.join(fakes["hdf5"], "bin"), os.path.join(fakes["netcdf"], "bin"),
         fakes["bindir"], env.get("PATH", "")])
    if extra:
        env.update(extra)
    return env


def run(args, env, cwd):
    p = subprocess.run(["bash", SCRIPT] + args, env=env, cwd=cwd,
                       stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                       text=True, timeout=180)
    return p.returncode, p.stdout, p.stderr


CHECKS = []


def check(name, cond, detail=""):
    CHECKS.append((name, bool(cond), detail))
    print(f"{'ok  ' if cond else 'FAIL'} {name}" + (f"\n     {detail}" if detail and not cond else ""))


def main():
    work = tempfile.mkdtemp(prefix="machine-auto-")
    try:
        f = make_fakes(os.path.join(work, "fakes"))
        D = ["--print", "--src-dir=" + SRC]

        # 1. Explicit generic E3SM machine (mac): no --e3sm-root, no network.
        #    Must not die; must probe and reuse the fake local TPLs on PATH.
        rc, out, err = run(D + ["--profile=e3sm", "--machine=mac:gnu", "--yes"],
                           base_env(f), work)
        check("explicit mac/gnu e3sm: rc=0", rc == 0, err[-1200:])
        check("explicit mac/gnu e3sm: reusable NetCDF probed",
              f"-DNETCDF_DIR={f['netcdf']}" in out, out[-800:])
        check("explicit mac/gnu e3sm: reusable HDF5 probed",
              f"-DHDF5_ROOT={f['hdf5']}" in out, out[-800:])
        check("explicit mac/gnu e3sm: fallback + suggestion printed",
              "falling back" in err and "--machine=mac" in err
              and "local TPL probe" in err, err[-1200:])
        check("explicit mac/gnu e3sm: no catastrophic error",
              "requires a known machine" not in err, err[-1200:])

        # 2. --machine=auto matched via config_machines.xml NODENAME_REGEX
        #    to a generic (module-less) entry in a local E3SM checkout.
        rc, out, err = run(D + ["--profile=e3sm", "--machine=auto", "--yes"],
                           base_env(f, {"HOSTNAME": "fakebox1",
                                        "E3SM_ROOT": f["e3sm"]}), work)
        check("auto -> fakebox (generic XML entry): rc=0", rc == 0, err[-1200:])
        check("auto -> fakebox: suggestion names the machine",
              "--machine=fakebox" in err, err[-1200:])
        check("auto -> fakebox: NetCDF probed and reused",
              f"-DNETCDF_DIR={f['netcdf']}" in out, out[-800:])

        # 3. --machine=auto, host in no registry and no XML: uname says
        #    Darwin, so the generic mac entry is suggested and used.
        rc, out, err = run(D + ["--profile=e3sm", "--machine=auto", "--yes"],
                           base_env(f, {"FAKE_UNAME_S": "Darwin",
                                        "FAKE_UNAME_M": "arm64"}), work)
        check("auto unknown Darwin host: rc=0", rc == 0, err[-1200:])
        check("auto unknown Darwin host: suggests/uses mac",
              "--machine=mac" in err, err[-1200:])
        check("auto unknown Darwin host: NetCDF probed",
              f"-DNETCDF_DIR={f['netcdf']}" in out, out[-800:])

        # 4. An explicitly named bogus machine is still a hard error
        #    (validated against a known config_machines.xml via --e3sm-xml).
        rc, out, err = run(D + ["--profile=e3sm", "--machine=nosuchmachine", "--yes",
                                "--e3sm-xml=" + f["xml_generic"]],
                           base_env(f), work)
        check("explicit unknown machine: fails", rc != 0)
        check("explicit unknown machine: clear error",
              "unknown machine" in err, err[-800:])

        # 5. Standalone auto on an unknown host: unchanged behaviour --
        #    succeeds, and does NOT probe (probing is e3sm-fallback only,
        #    so standalone planning stays env-driven).
        rc, out, err = run(D, base_env(f, {"FAKE_UNAME_S": "FreeBSD"}), work)
        check("standalone auto unknown host: rc=0", rc == 0, err[-1200:])
        check("standalone: no local-TPL probing, NetCDF stays off",
              "local TPL probe" not in err and netcdf_not_in(out, f),
              out[-800:] + err[-800:])

        # 6. A CIME machine that DOES have <modules> keeps the normal
        #    e3sm-env path (bundled helper, --skip-query-machine-env):
        #    no local probing, env loaded from the XML.
        rc, out, err = run(D + ["--verbose", "--profile=e3sm", "--machine=auto",
                                "--yes", "--skip-query-machine-env",
                                "--e3sm-root=" + f["e3sm_modules"]],
                           base_env(f, {"HOSTNAME": "fakebox9"}), work)
        check("auto -> fakebox with modules: rc=0", rc == 0, err[-1500:])
        check("auto -> fakebox with modules: bundled e3sm_env used",
              "e3sm_env.py" in err, err[-1500:])
        check("auto -> fakebox with modules: no local probing",
              "local TPL probe" not in err, err[-1500:])

        fails = [c for c in CHECKS if not c[1]]
        print(f"\n{len(CHECKS) - len(fails)}/{len(CHECKS)} checks passed")
        return 1 if fails else 0
    finally:
        shutil.rmtree(work, ignore_errors=True)


def netcdf_not_in(out, f):
    return f"-DNETCDF_DIR={f['netcdf']}" not in out and \
        f"--with-netcdf={f['netcdf']}" not in out


if __name__ == "__main__":
    sys.exit(main())
