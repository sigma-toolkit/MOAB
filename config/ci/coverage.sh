#!/usr/bin/env bash
# Fast coverage of core mesh storage, topology, and geometry. Full I/O, MPI,
# and remapping validation belongs to the other CI jobs.
set -euo pipefail
cd "$(dirname "$0")/../.."

tests=(range_test TagTest Test_MBMeshSet TestTypeSequenceManager verdict_test
       test_Matrix3 test_adj GeomUtilTests coords_connect_iterate
       spherical_area_test arc_intx_tests intx_in_plane_test intx_on_sphere_test
       test_boundbox spatial_locator_test lloyd_smoother_grid_test)

# Some covered code runs on several threads (TestTypeSequenceManager starts
# std::threads). GCC's coverage counters are not atomic by default, so racing
# increments can leave negative branch counts in the .gcda files, which gcovr
# then rejects (https://gcc.gnu.org/bugzilla/show_bug.cgi?id=68080). Atomic
# counter updates make the counts exact.
covflags="--coverage -fprofile-update=atomic"

case "${1:-}" in
    build)
        cmake -S . -B build_coverage -G Ninja -DCMAKE_BUILD_TYPE=Debug \
            -DENABLE_MPI=OFF -DENABLE_FORTRAN=OFF -DENABLE_HDF5=OFF \
            -DENABLE_NETCDF=OFF -DENABLE_PNETCDF=OFF -DENABLE_TEMPESTREMAP=OFF \
            -DENABLE_PYMOAB=OFF -DCMAKE_C_FLAGS="$covflags" \
            -DCMAKE_CXX_FLAGS="$covflags" -DCMAKE_EXE_LINKER_FLAGS="$covflags" \
            -DCMAKE_SHARED_LINKER_FLAGS="$covflags"
        timeout 10m cmake --build build_coverage --parallel 4 --target "${tests[@]}"
        ;;
    test)
        regex="$(IFS='|'; echo "${tests[*]}")"
        timeout 5m ctest --test-dir build_coverage --output-on-failure \
            --no-tests=error --timeout 60 --parallel 2 -R "^($regex)$"
        ;;
    report)
        # Count only branches a test can take. Each MB_CHK_* macro hides an
        # error-return branch and each stream or allocation a throw branch;
        # left in, they mark nearly every line as partial.
        timeout 5m gcovr --root . --filter 'src/' --xml-pretty \
            --exclude-throw-branches --exclude-unreachable-branches \
            --exclude-branches-by-pattern '.*\bMB_CHK_\w*ERR\w*\s*\(.*' \
            --output coverage.xml build_coverage
        ;;
    *) echo "Usage: $0 {build|test|report}" >&2; exit 2 ;;
esac
