#!/bin/sh
# A child that reads stdin must not consume subsequent manifest records.
set -eu
src_dir=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT HUP INT TERM
mkdir -p "$work/src/test/mbtempest_regression" "$work/build/tools" "$work/build/test/mbtempest_regression"
cat > "$work/build/tools/mbtempest" <<'TOOL'
#!/bin/sh
cat > /dev/null
: > "$2"
TOOL
cat > "$work/build/tools/mbpart" <<'TOOL'
#!/bin/sh
# Model a Metis-only mbpart: executable, but no --zoltan option.
echo 'Usage: mbpart --metis'
TOOL
chmod +x "$work/build/tools/mbtempest" "$work/build/tools/mbpart"
cat > "$work/src/test/mbtempest_regression/mbtempest_suite.manifest" <<'MANIFEST'
MESH|first|-f first.h5m
MESH|second|-f second.h5m
PART|needs_zoltan|2|first.h5m|second.h5m|target.h5m|source.h5m
MANIFEST
sed -e "s|@abs_top_srcdir@|$work/src|g" \
    -e "s|@abs_top_builddir@|$work/build|g" \
    -e 's|@MPIEXEC@|/usr/bin/true|g' -e 's|@MPIEXEC_NP@|-n|g' \
    "$src_dir/run_mbtempest_tests.sh.in" > "$work/runner.sh"
sh "$work/runner.sh" > "$work/output.log" 2>&1 || { cat "$work/output.log"; exit 1; }
cat "$work/output.log"
grep -Fq 'mbtempest regression: 2 passed, 0 failed, 1 skipped' "$work/output.log"
