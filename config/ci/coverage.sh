#!/usr/bin/env bash
# Fast coverage of core mesh storage, topology, and geometry, plus the
# self-contained Gmsh reader test. Full I/O, MPI, and remapping validation
# belongs to the other CI jobs.
set -euo pipefail
cd "$(dirname "$0")/../.."

tests=(range_test TagTest Test_MBMeshSet TestTypeSequenceManager verdict_test
       test_Matrix3 test_adj GeomUtilTests coords_connect_iterate
       spherical_area_test arc_intx_tests intx_in_plane_test intx_on_sphere_test
       test_boundbox spatial_locator_test gmsh_test)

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
        # Leave out the branches GCC adds for C++ exception unwinding and the
        # ones it proves unreachable. Codecov counts a line with an untaken
        # branch as a partial (not hit), and nearly every line that calls
        # into the STL or MOAB has an exception edge that no test takes.
        # https://gcovr.com/en/stable/manpage.html (--exclude-throw-branches)
        timeout 5m gcovr --root . --filter 'src/' --exclude-throw-branches \
            --exclude-unreachable-branches --xml-pretty \
            --output coverage.xml build_coverage
        ;;
    *) echo "Usage: $0 {build|test|report}" >&2; exit 2 ;;
esac
