#!/usr/bin/env bash
# Preserve diagnostics without uploading the generated meshes or build products.
set -eu
mkdir -p ci-logs
for build_dir in "$@"; do
    [ -e "$build_dir" ] || continue
    while IFS= read -r -d '' log; do
        destination="ci-logs/${log#./}"
        mkdir -p "$(dirname "$destination")"
        cp "$log" "$destination"
    done < <(find "$build_dir" -type f \( -name '*.log' -o -name '*.err' -o -name '*.trs' -o -name '*.digest' \) ! -path '*/ci-logs/*' -print0)
done
