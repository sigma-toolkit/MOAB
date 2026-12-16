#!/usr/bin/env python3
"""
Generate install/E3SM-MACHINES.md: the machine x compiler x MPI-lib matrix
that E3SM's cime_config/machines/config_machines.xml currently supports.

The XML is the single source of truth. Never hand-edit the generated doc;
re-run this script instead, and use --check in CI/pre-commit to catch drift.

    # regenerate (needs an E3SM checkout)
    install/scripts/gen_machine_matrix.py --e3sm-root=$E3SM_ROOT

    # fail (exit 1) if the committed doc is out of date w.r.t. that checkout
    install/scripts/gen_machine_matrix.py --e3sm-root=$E3SM_ROOT --check

    # also scan MOAB docs/scripts for compiler names the XML doesn't know
    # (stale hand-written lists); exit 1 if any are found
    install/scripts/gen_machine_matrix.py --e3sm-root=$E3SM_ROOT --lint-docs

For each machine this reports every compiler in <COMPILERS> (first entry =
CIME/install-moab default) and whether the XML has a <modules> block that
actually selects that compiler. A compiler that is *listed* but has *no*
matching <modules> block is flagged "no env": nothing is loaded for it, so
an install-moab.sh --profile=e3sm build on it will silently get the wrong
(or an empty) environment.

Compiler-attribute matching follows CIME's EnvMachSpecific: the attribute is
a regex matched with re.match(value + "$", compiler); a leading "!" negates.
"""
import argparse
import hashlib
import os
import re
import subprocess  # nosec B404 -- only runs git on the given checkout
import sys
# Input is E3SM's own config_machines.xml from a checkout the user names.
# ElementTree never resolves external entities, and expat >= 2.4.1 (see
# pyexpat.EXPAT_VERSION) rejects entity-expansion bombs; see "XML
# vulnerabilities" in the Python xml module docs. defusedxml would add a
# dependency without closing a hole for this trusted, local input.
import xml.etree.ElementTree as ET  # nosec B405

HERE = os.path.dirname(os.path.abspath(__file__))
INSTALL_DIR = os.path.dirname(HERE)
DEFAULT_OUT = os.path.join(INSTALL_DIR, "E3SM-MACHINES.md")
XML_REL = os.path.join("cime_config", "machines", "config_machines.xml")


def attr_matches(attr, value):
    """CIME-style attribute match. attr None => unfiltered (always matches)."""
    if attr is None:
        return True
    neg = attr.startswith("!")
    pat = attr[1:] if neg else attr
    try:
        hit = re.match(pat + "$", value) is not None
    except re.error:
        hit = pat == value
    return hit != neg


def split_list(text):
    return [t.strip() for t in (text or "").replace("\n", " ").split(",") if t.strip()]


def parse_machines(xml_path):
    root = ET.parse(xml_path).getroot()  # nosec B314 -- see the import note
    machines = []
    for m in root.iter("machine"):
        name = m.get("MACH")
        if not name:
            continue
        compilers = split_list(m.findtext("COMPILERS"))
        mpilibs = split_list(m.findtext("MPILIBS"))
        desc = " ".join((m.findtext("DESC") or "").split())
        supported = (m.findtext("SUPPORTED_BY") or "").strip()
        # compiler-keyed blocks: <modules compiler=..> and <environment_variables compiler=..>
        mod_attrs = [e.get("compiler") for e in m.iter("modules")]
        env_attrs = [e.get("compiler") for e in m.iter("environment_variables")]
        per = []
        for c in compilers:
            # "specific" = a block whose compiler attr is present AND matches.
            if any(a is not None and attr_matches(a, c) for a in mod_attrs):
                mods = "specific"
            elif any(a is None for a in mod_attrs):
                mods = "generic"   # unfiltered <modules>: same modules for every compiler
            else:
                mods = "none"      # nothing loads for this compiler: stale/unvalidated
            envs = any(a is not None and attr_matches(a, c) for a in env_attrs)
            per.append((c, mods, envs))
        has_generic_mods = any(a is None for a in mod_attrs)
        machines.append(dict(name=name, desc=desc, supported=supported,
                             compilers=compilers, mpilibs=mpilibs, per=per,
                             has_generic_mods=has_generic_mods))
    return machines


def git_info(root):
    def g(*a):
        try:
            # Fixed argv (no shell): git with the checkout path as -C.
            return subprocess.check_output(["git", "-C", root] + list(a),  # nosec B603 B607
                                           stderr=subprocess.DEVNULL, text=True).strip()
        except Exception:
            return ""
    return g("rev-parse", "--short=10", "HEAD"), g("show", "-s", "--format=%cs", "HEAD")


def trunc(s, n=70):
    return s if len(s) <= n else s[: n - 1].rstrip() + "…"


def render(machines, root, xml_path):
    sha, cdate = git_info(root)
    xml_sha = hashlib.sha256(open(xml_path, "rb").read()).hexdigest()[:12]
    all_c = sorted({c for m in machines for c in m["compilers"]})
    out = []
    w = out.append
    w("# E3SM machine / compiler support matrix")
    w("")
    w("> **GENERATED FILE — do not edit by hand.** Regenerate with")
    w("> `install/scripts/gen_machine_matrix.py --e3sm-root=$E3SM_ROOT`; verify with `--check`.")
    w("")
    w(f"- Source: `{XML_REL}`")
    w(f"- E3SM commit: `{sha or 'unknown'}` ({cdate or 'unknown date'})")
    w(f"- XML sha256 (first 12): `{xml_sha}`")
    w(f"- Machines: {len(machines)}, distinct compiler names: {len(all_c)}")
    w("")
    w("## How to read this")
    w("")
    w("- Use the **CIME names below** with `install-moab.sh --machine=NAME:COMPILER "
      "--profile=e3sm` (e.g. `--machine=aurora:intelgpu`). Names like `oneapi-ifx` "
      "or `gnu` are **not** valid unless they appear in the machine's row.")
    w("- The **first** compiler listed is the default CIME (and install-moab.sh, "
      "when `--compiler` is omitted) picks.")
    w("- **modules** column: `specific` = a `<modules compiler=...>` block selects this "
      "compiler; `generic` = only an unfiltered `<modules>` block exists, so the same "
      "modules load for every compiler (compiler differences, if any, come from env vars "
      "or the loaded module stack); `none` (⚠) = the machine has no `<modules>` block "
      "at all, so nothing is loaded and the entry is unvalidated for MOAB builds.")
    w("- **env vars**: `yes` if a compiler-specific `<environment_variables>` block also matches.")
    w("")
    w("## Matrix")
    w("")
    w("| Machine | Compilers (default first) | MPI libs | Supported by |")
    w("|---|---|---|---|")
    for m in sorted(machines, key=lambda x: x["name"]):
        comps = []
        for i, (c, mods, envs) in enumerate(m["per"]):
            tag = " ⚠" if mods == "none" else ""
            comps.append(f"**`{c}`**{tag}" if i == 0 else f"`{c}`{tag}")
        w(f"| `{m['name']}` | {', '.join(comps) or '—'} | "
          f"{', '.join('`'+x+'`' for x in m['mpilibs']) or '—'} | {m['supported'] or '—'} |")
    w("")
    w("⚠ = no `<modules>` block applies to this compiler (see per-machine detail).")
    w("")
    w("## Per-machine detail")
    w("")
    for m in sorted(machines, key=lambda x: x["name"]):
        w(f"### `{m['name']}`")
        w("")
        if m["desc"]:
            w(f"{trunc(m['desc'], 200)}")
            w("")
        w("| Compiler | modules | env vars | `install-moab.sh` flag |")
        w("|---|---|---|---|")
        for i, (c, mods, envs) in enumerate(m["per"]):
            dflt = " (default)" if i == 0 else ""
            w(f"| `{c}`{dflt} | {mods} | "
              f"{'yes' if envs else '—'} | `--machine={m['name']}:{c}` |")
        if not m["compilers"]:
            w("| — | — | — | — |")
        w("")
    return "\n".join(out) + "\n"


# Names that show up in MOAB docs/scripts as compiler identifiers.
LINT_FILES = ["INSTALL-MOAB.md", "CONTRIBUTING-MACHINES.md", "install-moab.sh",
              "install-bootstrap.sh", "install-bootstrap-e3sm.sh"]
# --machine=NAME:COMPILER shortcuts and "NAME  comp1,comp2" table rows.
RE_SHORTCUT = re.compile(r"--machine=([A-Za-z0-9_-]+):([A-Za-z0-9_.-]+)")
RE_ROW = re.compile(r"^\s{2}([a-z][a-z0-9-]+)\s{2,}([a-z][a-z0-9,.*-]+)\s*$")


def lint_docs(machines):
    known = {m["name"]: set(m["compilers"]) for m in machines}
    problems = []
    for fn in LINT_FILES:
        p = os.path.join(INSTALL_DIR, fn)
        if not os.path.isfile(p):
            continue
        for ln, line in enumerate(open(p, encoding="utf-8", errors="replace"), 1):
            for mach, comp in RE_SHORTCUT.findall(line):
                if mach in known and comp not in known[mach]:
                    problems.append((fn, ln, f"--machine={mach}:{comp} "
                                     f"(XML has: {','.join(sorted(known[mach]))})"))
            r = RE_ROW.match(line)
            if r and r.group(1) in known:
                listed = {c for c in r.group(2).split(",") if c and c != "..." and "*" not in c}
                bad = listed - known[r.group(1)]
                if bad:
                    problems.append((fn, ln, f"{r.group(1)} lists {','.join(sorted(bad))} "
                                     f"(XML has: {','.join(sorted(known[r.group(1)]))})"))
    return problems


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--e3sm-root", default=os.environ.get("E3SM_ROOT"),
                    help="E3SM checkout (default: $E3SM_ROOT)")
    ap.add_argument("--output", default=DEFAULT_OUT)
    ap.add_argument("--check", action="store_true",
                    help="don't write; exit 1 if --output differs from a fresh render")
    ap.add_argument("--lint-docs", action="store_true",
                    help="exit 1 if MOAB docs/scripts name compilers the XML doesn't list")
    a = ap.parse_args()

    if not a.e3sm_root:
        sys.exit("error: pass --e3sm-root=PATH or set $E3SM_ROOT")
    xml_path = os.path.join(a.e3sm_root, XML_REL)
    if not os.path.isfile(xml_path):
        sys.exit(f"error: {xml_path} not found")

    machines = parse_machines(xml_path)
    text = render(machines, a.e3sm_root, xml_path)
    rc = 0

    if a.check:
        cur = open(a.output, encoding="utf-8").read() if os.path.isfile(a.output) else ""
        if cur != text:
            print(f"STALE: {a.output} differs from {xml_path}; regenerate it.", file=sys.stderr)
            rc = 1
        else:
            print(f"up to date: {a.output}")
    else:
        with open(a.output, "w", encoding="utf-8") as f:
            f.write(text)
        print(f"wrote {a.output} ({len(machines)} machines)")

    if a.lint_docs:
        probs = lint_docs(machines)
        for fn, ln, msg in probs:
            print(f"STALE-DOC {fn}:{ln}: {msg}", file=sys.stderr)
        if probs:
            rc = 1
        else:
            print("lint-docs: no stale compiler names found")
    return rc


if __name__ == "__main__":
    sys.exit(main())
