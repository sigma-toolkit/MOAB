#!/usr/bin/env python3
"""
Emit a sourceable bash snippet from E3SM's config_machines.xml for a given
(machine, compiler) pair.

Used by install-moab.sh under --profile=e3sm to load the same modules and
environment variables that an E3SM build on the target machine would use,
without duplicating that knowledge inside install-moab.sh.

Default (and recommended) resolution is a direct parse of config_machines.xml
-- all the modules/env-vars E3SM defines live in that one file, so only the
XML is needed (--xml=FILE, or --e3sm-root=CHECKOUT). It has no dependency on a
CIME copy, so it cannot drift out of sync with the XML the way
query_machine_env (which bundles its own CIME) can. Block matching follows
CIME's attribute rules: regex compiler/mpilib ("gnu.*", "!gnu", ".*gpu") and
blocks keyed on other settings (DEBUG, BUILD_THREADED, ...) don't apply.

Output goes to stdout. Diagnostics go to stderr. Exit codes:
    0  success
    2  argument / lookup failure (machine not in XML, XML missing, ...)
    3  XML parse / unexpected error

Optional: --cime uses CIME's Machines class (needs --e3sm-root with cime/),
falling back to the XML parse if it fails.

Variable substitution: we deliberately do NOT use CIME's get_resolved_value()
because it eagerly resolves $ENV{}/$SHELL{} against the LOCAL env (the host
generating the script), which is wrong when generating on a login node /
laptop and consuming on a different machine. Instead we translate:
    $ENV{VAR}     -> ${VAR:-}      (safe under set -u; resolves at source time)
    $SHELL{cmd}   -> $(cmd)        (resolves at source time on the target)
This keeps the emitted snippet portable and idempotent.
"""

# Targets Python >= 3.5 for HPC portability. Some sites (NERSC Perlmutter
# default python3 at time of writing) ship Python older than 3.7, which
# rules out `from __future__ import annotations` (3.7+) and PEP 585
# generics like `tuple[str, bool]` (3.9+). Type hints are dropped
# throughout for the same reason -- runtime behavior doesn't need them.
import argparse
import re
import sys
from pathlib import Path


# ---------- variable substitution -------------------------------------------------

_RE_SHELL = re.compile(r"\$SHELL\{([^}]*)\}")     # nested {} not used in any current entry
_RE_ENV = re.compile(r"\$ENV\{([A-Za-z_][A-Za-z0-9_]*)\}")


def translate_value(raw):
    r"""CIME-syntax -> bash-syntax. Returns (translated, needs_outer_double_quotes).

    Subtlety: when the value is a pure $SHELL{...} expression we MUST emit it
    as `export VAR=$(...)` without outer double quotes. Bash's parsing of
    "$(...)" does NOT strip backslashes from \" inside the $(); the inner
    shell treats \" as a literal " character (bash's \ escape rule applied
    to the next char), so `echo \"foo\"` produces the literal text "foo"
    (with quotes), and the outer assignment captures those quotes. Sourcing
    emitted snippets from config_machines.xml's
        $SHELL{if [ -z "$X" ]; then echo /path; else echo "$X"; fi}
    pattern was therefore setting the variable to a literal "" (when X was
    unset) instead of the path. Verified empirically:
        T="$(echo \"foo\")"   # bash $T == "foo" (literal quotes), not foo

    For a pure $SHELL{} the right form is `export VAR=$(if ...; then echo
    /path; else echo "$X"; fi)` -- no outer quotes, inner quotes work.

    For mixed content (literal prefix + $ENV{} reference), keep the outer
    "..." wrapping with ${VAR:-} for safety under set -u.
    """
    if raw is None:
        return ("", False)

    raw_stripped = raw.strip()
    is_pure_shell = (
        raw_stripped.startswith("$SHELL{")
        and raw_stripped.endswith("}")
        and raw_stripped.count("$SHELL{") == 1
    )

    out = _RE_SHELL.sub(lambda m: f"$({m.group(1)})", raw)
    out = _RE_ENV.sub(lambda m: "${" + m.group(1) + ":-}", out)

    if is_pure_shell:
        # No outer quoting; the inner $() parses its own quotes correctly.
        return (out, False)

    # Otherwise we'll wrap in "..." -- escape \ and " so they survive.
    out = out.replace("\\", "\\\\").replace('"', r"\"")
    return (out, True)


def _attr_match(pattern, value):
    """CIME EnvMachSpecific-style attribute match: regex re.match(pattern + "$",
    value); a leading "!" negates. (E3SM's XML uses e.g. compiler="gnu.*",
    "!gnu", ".*gpu".)"""
    neg = pattern.startswith("!")
    pat = pattern[1:] if neg else pattern
    try:
        hit = re.match(pat + "$", value) is not None
    except re.error:
        hit = pat == value
    return hit != neg


# Attributes whose value we know and can evaluate. Any other attribute on a
# block (DEBUG, BUILD_THREADED, unit_testing, queue, ...) describes a case
# setting we don't have; those blocks only apply at CIME's defaults, i.e.
# never for MOAB's plain build, except an explicit "FALSE".
def block_matches(attrs, compiler, mpilib):
    for k, v in (attrs or {}).items():
        if k == "compiler":
            if not _attr_match(v, compiler):
                return False
        elif k == "mpilib":
            if not _attr_match(v, mpilib):
                return False
        elif v.strip().upper() != "FALSE":
            return False
    return True


# ---------- Tier 1: CIME API ------------------------------------------------------


def emit_via_cime(e3sm_root, machine, compiler, mpilib, shell_lang="sh"):
    """Walk the XML via CIME's Machines class. Raises on lookup failure."""
    sys.path.insert(0, str(e3sm_root / "cime"))
    from CIME.XML.machines import Machines  # type: ignore

    m = Machines(machine=machine)
    mach_node = m.machine_node

    # Resolve mpilib if not specified: pick first listed in <MPILIBS>
    if not mpilib:
        mpilibs = m.get_value("MPILIBS") or ""
        mpilib = mpilibs.split(",")[0].strip() if mpilibs else ""

    # Validate compiler is supported on this machine (warning only -- user may know better)
    compilers = (m.get_value("COMPILERS") or "").split(",")
    if compiler not in [c.strip() for c in compilers if c.strip()]:
        sys.stderr.write(
            f"# WARN: compiler '{compiler}' not in {machine}'s COMPILERS={compilers}; proceeding\n"
        )

    print(f"# === e3sm_env.py output: machine={machine} compiler={compiler} mpilib={mpilib} ===")
    print(f"# (via CIME API at {e3sm_root}/cime)")
    print()

    # Module system: source the init script, then issue commands
    ms_node = m.get_child("module_system")
    if ms_node is not None:
        init_node = m.get_optional_child("init_path", attributes={"lang": shell_lang}, root=ms_node)
        cmd_node = m.get_optional_child("cmd_path", attributes={"lang": shell_lang}, root=ms_node)
        init_path = m.text(init_node) if init_node is not None else ""
        cmd_path = m.text(cmd_node) if cmd_node is not None else "module"
        if init_path:
            print(f"# Lmod / module-system init")
            print(f"if [ -f '{init_path}' ]; then")
            print(f"    . '{init_path}'")
            print(f"else")
            print(f"    echo 'WARN [e3sm_env]: module init script not found at {init_path}' >&2")
            print(f"fi")
            print()

        # Modules
        emitted_any = False
        for blk in m.get_children("modules", root=ms_node):
            attrs = m.attrib(blk) or {}
            if not block_matches(attrs, compiler, mpilib):
                continue
            if not emitted_any:
                print("# Module loads")
                emitted_any = True
            for cmd in m.get_children(root=blk):
                action = (m.attrib(cmd) or {}).get("name", "load")
                args_str = (m.text(cmd) or "").strip()
                if not args_str:
                    continue
                # `module purge` etc. take no args
                if action in ("purge",):
                    print(f"{cmd_path} {action}")
                elif action == "swap":
                    # e.g. <command name="swap">PrgEnv-pgi PrgEnv-gnu</command>
                    print(f"{cmd_path} swap {args_str}")
                else:
                    print(f"{cmd_path} {action} {args_str}")
        if emitted_any:
            print()

    # Environment variables
    emitted_env_header = False
    saw_hdf5_root = False
    for blk in m.get_children("environment_variables", root=mach_node):
        attrs = m.attrib(blk) or {}
        if not block_matches(attrs, compiler, mpilib):
            continue
        if not emitted_env_header:
            print("# Environment variables")
            emitted_env_header = True
        for env in m.get_children("env", root=blk):
            name = (m.attrib(env) or {}).get("name")
            raw = m.text(env)
            if not name:
                continue
            if name == "HDF5_ROOT":
                saw_hdf5_root = True
            translated, needs_quotes = translate_value(raw)
            if needs_quotes:
                print(f'export {name}="{translated}"')
            else:
                print(f'export {name}={translated}')
    if emitted_env_header:
        print()

    # HDF5_ROOT gap diagnostic. Bebop / Improv / Cray machines deliberately
    # don't export HDF5_ROOT in config_machines.xml, but install-moab.sh
    # requires it. Surface this clearly so the user knows to pass --hdf5-root=.
    if not saw_hdf5_root:
        print(f"# NOTE [e3sm_env]: machine '{machine}' does not export HDF5_ROOT in config_machines.xml.")
        print(f"# If install-moab.sh fails with 'HDF5_ROOT is not set', either:")
        print(f"#   * pass --hdf5-root=PATH explicitly, or")
        print(f"#   * load a separate hdf5 module that exports it, or")
        print(f"#   * for Cray PrgEnv: HDF5 lives at \\$CRAY_HDF5_PARALLEL_PREFIX after `module load cray-hdf5-parallel`")
        print()
    print(f"# === end e3sm_env.py output ===")


# ---------- Tier 2: direct XML fallback -------------------------------------------


def emit_via_xml(xml_path, machine, compiler, mpilib, shell_lang="sh"):
    """Pure-stdlib default: walk config_machines.xml with ElementTree. Needs only
    the XML file -- no CIME import, so it can't drift out of sync with a
    CIME copy (the failure mode of Tier 1 / query_machine_env)."""
    import xml.etree.ElementTree as ET

    tree = ET.parse(xml_path)
    root = tree.getroot()
    mach_node = root.find(f"./machine[@MACH='{machine}']")
    if mach_node is None:
        sys.stderr.write(f"ERROR: machine '{machine}' not found in {xml_path}\n")
        sys.exit(2)

    if not mpilib:
        mpilibs = (mach_node.findtext("MPILIBS") or "").strip()
        mpilib = mpilibs.split(",")[0].strip() if mpilibs else ""

    compilers = [c.strip() for c in (mach_node.findtext("COMPILERS") or "").split(",") if c.strip()]
    if compiler not in compilers:  # exact: COMPILERS lists concrete names
        sys.stderr.write(
            f"# WARN: compiler '{compiler}' not in {machine}'s COMPILERS={compilers}; proceeding\n"
        )

    print(f"# === e3sm_env.py output: machine={machine} compiler={compiler} mpilib={mpilib} ===")
    print(f"# (via direct XML parse of {xml_path})")
    print()

    ms_node = mach_node.find("module_system")
    if ms_node is not None:
        init_node = ms_node.find(f"./init_path[@lang='{shell_lang}']")
        cmd_node = ms_node.find(f"./cmd_path[@lang='{shell_lang}']")
        init_path = (init_node.text if init_node is not None else "") or ""
        cmd_path = (cmd_node.text if cmd_node is not None else "module") or "module"
        if init_path:
            print(f"# Lmod / module-system init")
            print(f"if [ -f '{init_path}' ]; then")
            print(f"    . '{init_path}'")
            print(f"else")
            print(f"    echo 'WARN [e3sm_env]: module init script not found at {init_path}' >&2")
            print(f"fi")
            print()

        emitted_any = False
        for blk in ms_node.findall("modules"):
            if not block_matches(blk.attrib or {}, compiler, mpilib):
                continue
            if not emitted_any:
                print("# Module loads")
                emitted_any = True
            for cmd in list(blk):
                action = cmd.attrib.get("name", "load")
                args_str = (cmd.text or "").strip()
                if not args_str and action != "purge":
                    continue
                if action == "purge":
                    print(f"{cmd_path} {action}")
                elif action == "swap":
                    print(f"{cmd_path} swap {args_str}")
                else:
                    print(f"{cmd_path} {action} {args_str}")
        if emitted_any:
            print()

    emitted_env_header = False
    saw_hdf5_root = False
    for blk in mach_node.findall("environment_variables"):
        if not block_matches(blk.attrib or {}, compiler, mpilib):
            continue
        if not emitted_env_header:
            print("# Environment variables")
            emitted_env_header = True
        for env in blk.findall("env"):
            name = env.attrib.get("name")
            raw = env.text
            if not name:
                continue
            if name == "HDF5_ROOT":
                saw_hdf5_root = True
            translated, needs_quotes = translate_value(raw)
            if needs_quotes:
                print(f'export {name}="{translated}"')
            else:
                print(f'export {name}={translated}')
    if emitted_env_header:
        print()

    if not saw_hdf5_root:
        print(f"# NOTE [e3sm_env]: machine '{machine}' does not export HDF5_ROOT in config_machines.xml.")
        print(f"# If install-moab.sh fails with 'HDF5_ROOT is not set', either:")
        print(f"#   * pass --hdf5-root=PATH explicitly, or")
        print(f"#   * load a separate hdf5 module that exports it, or")
        print(f"#   * for Cray PrgEnv: HDF5 lives at \\$CRAY_HDF5_PARALLEL_PREFIX after `module load cray-hdf5-parallel`")
        print()
    print(f"# === end e3sm_env.py output ===")


# ---------- main ------------------------------------------------------------------


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("--xml", type=Path,
                    help="Path to a config_machines.xml (preferred; no E3SM checkout needed)")
    ap.add_argument("--e3sm-root", type=Path,
                    help="Path to E3SM checkout; its cime_config/machines/config_machines.xml "
                         "is used when --xml is not given")
    ap.add_argument("--machine", required=True,
                    help="Machine name as it appears in config_machines.xml (e.g. bebop, pm-cpu)")
    ap.add_argument("--compiler", required=True,
                    help="Compiler family (gnu, intel, cray, nvidia, aocc, ...)")
    ap.add_argument("--mpilib", default="",
                    help="MPI library (auto-detected from MPILIBS if omitted)")
    ap.add_argument("--shell-lang", default="sh", choices=["sh", "csh", "python"],
                    help="Shell flavour for module init script (default: sh)")
    ap.add_argument("--cime", action="store_true",
                    help="Opt in to the CIME-API tier (needs --e3sm-root with a cime/ dir); "
                         "falls back to the XML parse on failure. Default is XML-only.")
    ap.add_argument("--no-cime", action="store_true", help=argparse.SUPPRESS)  # legacy no-op
    args = ap.parse_args()

    if args.xml:
        cm_xml = args.xml.resolve()
    elif args.e3sm_root:
        cm_xml = args.e3sm_root.resolve() / "cime_config" / "machines" / "config_machines.xml"
    else:
        sys.stderr.write("ERROR: pass --xml=FILE or --e3sm-root=PATH\n")
        return 2
    if not cm_xml.is_file():
        sys.stderr.write(f"ERROR: {cm_xml} does not exist\n")
        return 2

    if args.cime and not args.no_cime:
        if not args.e3sm_root:
            sys.stderr.write("# --cime needs --e3sm-root; using direct XML parse\n")
        else:
            try:
                emit_via_cime(args.e3sm_root.resolve(), args.machine, args.compiler,
                              args.mpilib, shell_lang=args.shell_lang)
                return 0
            except SystemExit:
                raise
            except ImportError as e:
                sys.stderr.write(f"# Tier 1 (CIME API) unavailable ({e}); using direct XML parse\n")
            except Exception as e:
                sys.stderr.write(
                    f"# Tier 1 (CIME API) failed ({type(e).__name__}: {e}); using direct XML parse\n"
                )

    try:
        emit_via_xml(cm_xml, args.machine, args.compiler, args.mpilib,
                     shell_lang=args.shell_lang)
        return 0
    except SystemExit:
        raise
    except Exception as e:
        sys.stderr.write(f"ERROR [e3sm_env, XML parse]: {type(e).__name__}: {e}\n")
        return 3


if __name__ == "__main__":
    sys.exit(main())
