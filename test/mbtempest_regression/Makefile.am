# mbtempest remapping regression suite (autotools side).
#
# The matrix itself lives in mbtempest_suite.manifest, which CMake generates from
# CMakeLists.txt in this directory; run_mbtempest_tests.sh replays it. Both build systems
# therefore run the same steps, and a CMake test (mbtempest_manifest_in_sync) fails if the
# committed manifest stops matching what CMake registers.
#
# `make check` runs the whole matrix. It is also available on its own:
#
#   make mbtempestcheck                              — everything
#   make mbtempestcheck MBTEMPEST_TEST_FLAGS=--list  — list the steps
#   make mbtempestcheck-cgll                         — only steps whose name matches "cgll"
#   make mbtempestcheck MBTEMPEST_TEST_FLAGS=--serial-only
#
# Without TempestRemap, or without a usable mpiexec or mbpart, the script skips the steps it
# cannot run and reports them; with nothing runnable at all it exits 77 (automake: skipped).

AUTOMAKE_OPTIONS = foreign

TESTS = test_manifest_runner.sh

EXTRA_DIST = CMakeLists.txt \
             test_manifest_runner.sh \
             README.md \
             mbtempest_suite.manifest \
             run_mbtempest_tests.sh.in \
             run_partition.cmake \
             run_convergence_test.cmake \
             run_convergence_test.sh \
             verify_convergence.sh \
             generate_baselines.sh \
             generate_meshes.cpp \
             cmp_overlap_dump.py \
             cmp_stencil_dump.py \
             cmp_gll_assembly.py \
             cmp_apply_dump.py \
             cmpmaps_exact.py \
             cmpmaps_coords/run_cmpmaps_coords.cmake \
             cmpmaps_coords/scrip_like.cdl \
             cmpmaps_coords/mesh_like.cdl \
             cmpmaps_coords/moved_corner.cdl

# run_mbtempest_tests.sh is written by config.status, so it goes with the build, not the dist.
DISTCLEANFILES = run_mbtempest_tests.sh

# Output of the suite; `make clean` should not leave a stale work directory behind.
clean-local:
	-rm -rf $(builddir)/work

# The matrix converts TempestRemap .g meshes, which needs NetCDF; a PnetCDF-only build cannot
# run it (mbtempest rejects -T tempest input there), so it is left out of that configuration.
if ENABLE_mbtempest
if HAVE_TEMPESTREMAP
if HAVE_NETCDF
  TESTS += run_mbtempest_tests.sh
endif
endif
endif

.PHONY: mbtempestcheck

mbtempestcheck:
	$(SHELL) $(builddir)/run_mbtempest_tests.sh $(MBTEMPEST_TEST_FLAGS)

mbtempestcheck-%:
	$(SHELL) $(builddir)/run_mbtempest_tests.sh $(MBTEMPEST_TEST_FLAGS) $*
