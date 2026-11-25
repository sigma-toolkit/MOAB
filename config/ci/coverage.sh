#!/usr/bin/env bash
# Fast coverage of core mesh storage, topology, and geometry. Full I/O, MPI,
# and remapping validation belongs to the other CI jobs.
set -euo pipefail
cd "$(dirname "$0")/../.."

tests=(range_test TagTest Test_MBMeshSet TestTypeSequenceManager verdict_test
       test_Matrix3 test_adj GeomUtilTests coords_connect_iterate
       spherical_area_test arc_intx_tests intx_in_plane_test intx_on_sphere_test
       test_boundbox spatial_locator_test)

case "${1:-}" in
    build)
        # TestTypeSequenceManager queries from several threads. Without atomic counter
        # updates they race, and gcov reports negative branch counts that gcovr rejects.
        cov="--coverage -fprofile-update=atomic"
        cmake -S . -B build_coverage -G Ninja -DCMAKE_BUILD_TYPE=Debug \
            -DENABLE_MPI=OFF -DENABLE_FORTRAN=OFF -DENABLE_HDF5=OFF \
            -DENABLE_NETCDF=OFF -DENABLE_PNETCDF=OFF -DENABLE_TEMPESTREMAP=OFF \
            -DENABLE_PYMOAB=OFF -DCMAKE_C_FLAGS="$cov" \
            -DCMAKE_CXX_FLAGS="$cov" -DCMAKE_EXE_LINKER_FLAGS=--coverage \
            -DCMAKE_SHARED_LINKER_FLAGS=--coverage
        timeout 10m cmake --build build_coverage --parallel 4 --target "${tests[@]}"
        ;;
    test)
        regex="$(IFS='|'; echo "${tests[*]}")"
        timeout 5m ctest --test-dir build_coverage --output-on-failure \
            --no-tests=error --timeout 60 --parallel 2 -R "^($regex)$"
        ;;
    report)
        timeout 5m gcovr --root . --filter 'src/' --xml-pretty \
            --output coverage.xml build_coverage
        ;;
    *) echo "Usage: $0 {build|test|report}" >&2; exit 2 ;;
esac
