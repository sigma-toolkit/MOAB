#!/usr/bin/env python3
"""Generate debian/man/*.1, the manual pages of the MOAB command-line tools.

Each page has a hand-written NAME, SYNOPSIS and DESCRIPTION (the TOOLS table below)
and, as OPTIONS, the usage text the tool itself prints, captured by running it. The
pages are committed; regenerate them when a tool's options change or a tool is added:

    # against an installed serial MOAB (moab-bin), or a build tree's bin directory
    debian/gen-manpages.py [--bindir /usr/bin] [--outdir debian/man]
    # report pages that no longer match the tools' help text (exit status 1)
    debian/gen-manpages.py --check

The version and date in each page come from the latest debian/changelog entry, so
regenerating without a changelog change reproduces the committed pages exactly.
A tool found in BINDIR but missing from TOOLS is reported: add an entry for it.
"""
import argparse
import email.utils
import filecmp
import os
import re
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))

# name: (summary, [synopsis lines], description, help args, markdown page or None)
TOOLS = {
    "h5minfo": ("print the contents of a MOAB native HDF5 (.h5m) file",
                ["h5minfo FILE"],
                "h5minfo prints a summary of a MOAB native HDF5 (.h5m) file: the element "
                "groups, sets, tags and their sizes, read directly with the mhdf library "
                "without loading the mesh into MOAB.", [], None),
    "h5mvalidate": ("check the structure of a MOAB native HDF5 (.h5m) file",
                    ["h5mvalidate FILE [VERBOSE]"],
                    "h5mvalidate checks that a MOAB native HDF5 (.h5m) file is internally "
                    "consistent: connectivity, set contents, adjacencies and tag data refer to "
                    "valid entities. Pass any second argument for verbose output.", [], None),
    "hexmodops": ("build sample meshes for local hex modification operations",
                  ["hexmodops [\\-g|\\-h5m|\\-vtk] {\\-ap|\\-foc|\\-fs|\\-cp|\\-tcp|\\-thp} ..."],
                  "hexmodops builds small hexahedral meshes that illustrate the local hex "
                  "modification operations (atomic pillow, face open-collapse, face shrink, "
                  "chord push, triple chord push, triple hex push) and writes them in "
                  "ExodusII, MOAB native (.h5m) or VTK format.", [], "hexmodops.md"),
    "mbcleantags": ("remove or rename tags in a MOAB mesh file",
                    ["mbcleantags [options]"],
                    "mbcleantags reads a mesh file, deletes or renames the requested tags and "
                    "writes the result.", ["--help"], "mbcleantags.md"),
    "mbcmpfiles": ("compare tag data between two .h5m files of the same mesh",
                   ["mbcmpfiles \\-i FILE1 \\-j FILE2 [\\-o OUT] [options]"],
                   "mbcmpfiles compares two MOAB .h5m files that describe the same mesh, "
                   "matching entities by GLOBAL_ID, and writes a file that carries the "
                   "per-entity difference of every compared tag.", ["--help"], "compareFiles.md"),
    "mbconvert": ("convert mesh files between the formats MOAB supports",
                  ["mbconvert [options] INPUT_FILE [INPUT_FILE ...] OUTPUT_FILE"],
                  "mbconvert reads one or more mesh files and writes them in another format, "
                  "chosen from the output file extension or with \\-f. Subsets of the input "
                  "(by material set, Dirichlet or Neumann set, geometric entity or dimension) "
                  "can be extracted, and reader and writer options passed through with \\-O "
                  "and \\-o.", ["-h"], "mbconvert.md"),
    "mbdepth": ("tag mesh entities with their depth from the skin",
                ["mbdepth [\\-t TAG_NAME] INPUT_FILE OUTPUT_FILE"],
                "mbdepth computes, for every element, its topological distance from the "
                "boundary (skin) of the mesh, stores it in a tag (named with \\-t) and writes "
                "the mesh to OUTPUT_FILE.", [], "mbdepth.md"),
    "mbgsets": ("export entity-set parent/child relations as a graph",
                ["mbgsets [options] INPUT_FILE [OUTPUT_FILE]"],
                "mbgsets writes the parent/child relations between the entity sets of a mesh "
                "file, such as the geometric topology sets, as a graph for inspection or "
                "plotting.", ["-h"], "mbgsets.md"),
    "mbhonodes": ("add higher-order nodes to an existing mesh",
                  ["mbhonodes [options] INPUT_FILE OUTPUT_FILE"],
                  "mbhonodes adds mid-edge, mid-face and mid-region nodes to the elements of "
                  "a mesh, for example to turn hex8 elements into hex27 elements.", ["-h"], "mbhonodes.md"),
    "mbintxchk": ("verify a precomputed mesh intersection",
                  ["mbintxchk \\-s SOURCE \\-t TARGET \\-i INTERSECTION [options]"],
                  "mbintxchk checks an intersection mesh against its source and target "
                  "meshes: the areas of the intersection cells of every source and target "
                  "element must add up to that element's own area. The per-element "
                  "differences are written to verification files.", ["--help"], "mbIntxCheck.md"),
    "mbmem": ("report the memory MOAB uses to hold a mesh",
              ["mbmem [\\-H|\\-b|\\-k|\\-m] FILE [FILE ...]"],
              "mbmem loads mesh files and reports the memory MOAB uses for entities, "
              "adjacencies, sets and tags.", ["-h"], "mbmem.md"),
    "mbmerge": ("merge mesh files or coincident entities",
                ["mbmerge [options] INPUT_FILE [INPUT_FILE ...] OUTPUT_FILE"],
                "mbmerge reads one or more mesh files and merges coincident vertices and "
                "higher-dimensional entities, within a tolerance, before writing the result.",
                ["-h"], "mbmerge.md"),
    "mbpart": ("partition a mesh for parallel runs",
               ["mbpart [options] NUM_PARTS INPUT_FILE OUTPUT_FILE"],
               "mbpart partitions a mesh into the given number of parts with METIS or "
               "Zoltan (when MOAB was built with them) and writes it with the partition "
               "recorded, so that a parallel run can read it with PARALLEL=READ_PART.",
               ["-h"], "mbpart.md"),
    "mbquality": ("compute element quality metrics",
                  ["mbquality INPUT_FILE [OUTPUT_FILE]"],
                  "mbquality computes the verdict quality metrics of every element in a "
                  "mesh, prints summary statistics and, if OUTPUT_FILE is given, writes the "
                  "mesh with the metrics stored as tags.", [], "mbquality.md"),
    "mbsize": ("list the entities in a mesh file with size statistics",
               ["mbsize [options] INPUT_FILE [INPUT_FILE ...]"],
               "mbsize prints, for each entity type in a mesh file, the number of entities "
               "and statistics of their sizes (length, area or volume), optionally per "
               "geometric entity, material set or boundary set.", ["-h"], "mbsize.md"),
    "mbskin": ("compute the skin (boundary) of a mesh",
               ["mbskin [options] INPUT_FILE [OUTPUT_FILE]"],
               "mbskin finds the skin, the boundary faces or edges, of a mesh. It can "
               "write the skin or the whole mesh, tag the skin vertices, or put the skin in "
               "a Neumann set.", ["-h"], "mbskin.md"),
    "mbslavepart": ("partition a mesh to follow the partition of another mesh",
                    ["mbslavepart [options]"],
                    "mbslavepart infers a partition for a slave mesh from the partition of "
                    "a master mesh that covers the same domain, so that overlapping parts of "
                    "the two meshes are assigned to the same process.", ["--help"], "mbslavepart.md"),
    "mbsurfplot": ("plot the mesh of a geometric surface",
                   ["mbsurfplot [\\-g|\\-p|\\-s] SURFACE_ID INPUT_FILE"],
                   "mbsurfplot projects the mesh of one geometric surface to a plane and "
                   "writes it to standard output as a gnuplot, PostScript or SVG plot.",
                   ["-h"], "mbsurfplot.md"),
    "mbtagprop": ("propagate tags from entity sets to their contents",
                  ["mbtagprop [options] INPUT_FILE OUTPUT_FILE"],
                  "mbtagprop copies tag values from entity sets, such as material or "
                  "boundary sets, onto the mesh entities those sets contain, and writes the "
                  "result.", ["-h"], "mbtagprop.md"),
    "mbumr": ("refine a mesh uniformly",
              ["mbumr [options] INPUT_FILE [INPUT_FILE ...]"],
              "mbumr applies uniform mesh refinement to a mesh, one or more levels deep, "
              "and writes the refined mesh hierarchy.", ["-h"], "mbumr.md"),
    "spheredecomp": ("build an all-hex mesh of spheres embedded in a substrate",
                     ["spheredecomp INPUT_MESH OUTPUT_MESH"],
                     "spheredecomp reads vertices tagged with sphere radii and builds an "
                     "all-hexahedral mesh that resolves each sphere inside the surrounding "
                     "substrate.", [], "spheredecomp.md"),
}


def esc(text):
    """Escape plain text for roff: backslashes, minus signs, leading dots/quotes."""
    text = text.replace("\\", "\\e").replace("-", "\\-")
    return "\n".join(("\\&" + l if l.startswith((".", "'")) else l) for l in text.splitlines())


def changelog_version_date(changelog):
    """Upstream version and "Month YYYY" of the latest debian/changelog entry."""
    with open(changelog) as f:
        text = f.read()
    m = re.match(r"\S+ \(([^)]+)\)", text)
    version = re.sub(r"-[^-]*$", "", m.group(1)) if m else "unknown"
    t = re.search(r"^ -- .*?>  (.+)$", text, re.M)
    date = email.utils.parsedate_to_datetime(t.group(1)).strftime("%B %Y") if t else ""
    return version, date


def capture_help(bindir, name, args):
    env = dict(os.environ, OMPI_ALLOW_RUN_AS_ROOT="1", OMPI_ALLOW_RUN_AS_ROOT_CONFIRM="1")
    exe = os.path.join(bindir, name)
    p = subprocess.run([exe] + args, capture_output=True, text=True,
                       timeout=30, stdin=subprocess.DEVNULL, env=env)
    out = (p.stdout + p.stderr).replace(exe, name)
    lines = [l.rstrip() for l in out.splitlines()]
    # drop leading/trailing blank lines and the "Invalid flag"/missing-argument noise
    lines = [l for l in lines if not re.match(r"^(No (input|output) file|Unexpected argument)", l)]
    while lines and not lines[0].strip():
        lines.pop(0)
    while lines and not lines[-1].strip():
        lines.pop()
    return "\n".join(lines)


def page(bindir, version, date, name, summary, synopsis, desc, helpargs, md):
    others = sorted(t for t in TOOLS if t != name)
    out = [f'.TH {name.upper()} 1 "{date}" "MOAB {version}" "MOAB tools"',
           ".SH NAME", f"{name} \\- {summary}",
           ".SH SYNOPSIS"]
    for i, s in enumerate(synopsis):
        cmd, _, args = s.partition(" ")
        out += ([".br"] if i else []) + [".B " + cmd] + ([args] if args else [])
    out += [".SH DESCRIPTION", desc.replace("-", "\\-").replace("\\\\-", "\\-")]
    help_text = capture_help(bindir, name, helpargs)
    if help_text:
        out += [".SH OPTIONS", "The following is the tool's own usage summary:", ".PP",
                ".nf", ".ft CR", esc(help_text), ".ft", ".fi"]
    out += [".SH NOTES",
            "This is the serial build of MOAB. The OpenMPI and MPICH builds of the same "
            "tool are installed in",
            ".I /usr/lib/<triplet>/moab/openmpi/bin",
            "and",
            ".I /usr/lib/<triplet>/moab/mpich/bin",
            "by the moab\\-openmpi\\-bin and moab\\-mpich\\-bin packages."]
    out += [".SH SEE ALSO", ".nh", ", ".join(f"\\fB{t}\\fR(1)" for t in others) + ".", ".hy"]
    if md:
        out += [".PP", "The full documentation of this tool is in",
                f".IR \\%/usr/share/doc/moab\\-bin/{md} ."]
    out += [".PP", "MOAB home page: https://sigma.cels.anl.gov/moab\\-library/",
            ".SH AUTHORS", "The MOAB development team (Argonne National Laboratory and contributors)."]
    return "\n".join(out) + "\n"


def write_pages(bindir, outdir, version, date):
    os.makedirs(outdir, exist_ok=True)
    missing = [t for t in TOOLS if not os.access(os.path.join(bindir, t), os.X_OK)]
    if missing:
        sys.exit(f"error: not found or not executable in {bindir}: {' '.join(missing)}")
    for name, spec in TOOLS.items():
        with open(os.path.join(outdir, name + ".1"), "w") as f:
            f.write(page(bindir, version, date, name, *spec))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--bindir", default="/usr/bin",
                    help="directory with the serial MOAB tools (default: /usr/bin)")
    ap.add_argument("--outdir", default=os.path.join(HERE, "man"),
                    help="where to write the pages (default: debian/man)")
    ap.add_argument("--check", action="store_true",
                    help="do not write; exit 1 if a page in --outdir is out of date")
    a = ap.parse_args()
    version, date = changelog_version_date(os.path.join(HERE, "changelog"))
    if not os.path.isdir(a.bindir):
        sys.exit(f"error: --bindir {a.bindir} is not a directory "
                 "(install moab-bin, or point it at a serial build's bin directory)")

    unknown = sorted(t for t in os.listdir(a.bindir)
                     if os.path.isfile(os.path.join(a.bindir, t))
                     and (t.startswith("mb") or t.startswith("h5m")) and t not in TOOLS)
    for t in unknown:
        print(f"warning: {t} in {a.bindir} has no entry in TOOLS; add one to give it a page",
              file=sys.stderr)

    if not a.check:
        write_pages(a.bindir, a.outdir, version, date)
        print(f"wrote {len(TOOLS)} pages to {a.outdir} (MOAB {version}, {date})")
        return 0
    with tempfile.TemporaryDirectory() as tmp:
        write_pages(a.bindir, tmp, version, date)
        stale = [t for t in TOOLS
                 if not os.path.exists(os.path.join(a.outdir, t + ".1"))
                 or not filecmp.cmp(os.path.join(tmp, t + ".1"), os.path.join(a.outdir, t + ".1"),
                                    shallow=False)]
    for t in stale:
        print(f"out of date: {t}.1", file=sys.stderr)
    print(f"{len(TOOLS) - len(stale)}/{len(TOOLS)} pages up to date")
    return 1 if stale else 0


if __name__ == "__main__":
    sys.exit(main())
