# mbconvert / mbpart regression cases (autotools side).
#
# The cases live in tool_suite.manifest, which CMake generates from CMakeLists.txt in this
# directory; run_tool_tests.sh replays it with the same checks as run_tool_case.cmake. Both
# build systems therefore run the same cases, and a CMake test (tool_regression_manifest_in_sync)
# fails if the committed manifest stops matching what CMake registers.
#
# `make check` runs every case this build can. It is also available on its own:
#
#   make toolcheck                            — everything
#   make toolcheck TOOL_TEST_FLAGS=--list     — list the cases and whether they can run
#   make toolcheck-mbpart                     — only cases whose name matches "mbpart"
#   MOAB_UPDATE_GOLDS=1 make toolcheck        — rewrite the golds (then review the diff)
#
# A case whose tool or feature (NetCDF, TempestRemap, a partitioner) is not built is skipped;
# with nothing runnable at all the script exits 77 (automake: skipped).

AUTOMAKE_OPTIONS = foreign no-dependencies

AM_CPPFLAGS = -I$(top_builddir)/src -I$(top_srcdir)/src

# mesh_digest is a helper of the test, not a test: built by `make check`, never installed.
check_PROGRAMS = mesh_digest
mesh_digest_SOURCES = mesh_digest.cpp
mesh_digest_LDADD = $(top_builddir)/src/libMOAB.la

TESTS = run_tool_tests.sh

EXTRA_DIST = CMakeLists.txt \
             run_tool_case.cmake \
             run_tool_tests.sh.in \
             tool_suite.manifest \
             golds \
             inputs

# run_tool_tests.sh is written by config.status, so it goes with the build, not the dist.
DISTCLEANFILES = run_tool_tests.sh

clean-local:
	-rm -rf $(builddir)/work

.PHONY: toolcheck

toolcheck: mesh_digest$(EXEEXT)
	$(SHELL) $(builddir)/run_tool_tests.sh $(TOOL_TEST_FLAGS)

toolcheck-%: mesh_digest$(EXEEXT)
	$(SHELL) $(builddir)/run_tool_tests.sh $(TOOL_TEST_FLAGS) $*
