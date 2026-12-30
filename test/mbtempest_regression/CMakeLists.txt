# ==============================================================================
# mbtempest Regression Test Suite
# ==============================================================================
#
# Comprehensive integration and regression tests for the mbtempest CLI tool.
# Tests all discretization methods, option combinations, and parallel workflows.
#
# Usage:
#   cmake -DMOAB_BUILD_MBTEMPEST_TESTS=ON ..
#   make -j$(nproc)
#   ctest -L mbtempest                    # Run all mbtempest regression tests
#   ctest -L mbtempest_gen                # Mesh generation tests only
#   ctest -L mbtempest_remap              # Remapping tests only
#   ctest -L mbtempest_parallel           # Parallel tests only
#   ctest -L mbtempest_convergence        # Convergence analysis tests only
#   ctest -L mbtempest_options            # Advanced option tests only
#
# Baseline generation:
#   cmake -DMOAB_MBTEMPEST_GENERATE_BASELINES=ON ..
#   ctest -L mbtempest_gen -L mbtempest_remap
#   # Upload generated baselines from ${MBTEMPEST_BASELINE_DIR}
#
# URL: https://web.cels.anl.gov/projects/sigma/downloads/regression_baseline/
#      File: gold_mbtempest_baselines_v4.tar.gz (35 golden files + 4 base meshes)
#
#      The four base meshes travel with the golds deliberately: see the note above the symlink
#      block below. Regenerating them locally invalidates the gold comparison for invdist and
#      the bilinear family.
#
#      To update baselines:
#        1. cmake -DMOAB_MBTEMPEST_GENERATE_BASELINES=ON ..
#        2. ctest -L mbtempest  (or run generate_baselines.sh)
#        3. tar czf gold_mbtempest_baselines_vN.tar.gz -C baselines/ gold_*.nc \
#             -C <workdir> ne30.h5m ico30.h5m icod30.h5m rll90.h5m
#        4. Upload to server
#        5. Update MBTEMPEST_BASELINE_TARBALL and MBTEMPEST_BASELINE_SHA256 below
# ==============================================================================

add_test(NAME mbtempest_manifest_runner
  COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/test_manifest_runner.sh)
set_tests_properties(mbtempest_manifest_runner PROPERTIES TIMEOUT 30 LABELS "mbtempest")

# Guard: only build if TempestRemap is available. The matrix converts TempestRemap .g meshes,
# which needs NetCDF, so a PnetCDF-only build does not register it.
if(NOT MOAB_HAVE_TEMPESTREMAP OR NOT MOAB_HAVE_NETCDF)
  return()
endif()

option(MOAB_MBTEMPEST_GENERATE_BASELINES
  "Generate golden reference files instead of comparing against them" OFF)

# ==============================================================================
# Path setup
# ==============================================================================

set(MBTEMPEST_EXE ${EXECUTABLE_OUTPUT_PATH}/mbtempest)
set(MBCMPMAPS_EXE ${EXECUTABLE_OUTPUT_PATH}/mbcmpmaps)
set(MBPART_EXE ${EXECUTABLE_OUTPUT_PATH}/mbpart)
set(MBCMPFILES_EXE ${EXECUTABLE_OUTPUT_PATH}/mbcmpfiles)

# Land mask, stencil and apply checks for the masked high-order FV cases
add_executable(masked_stencil_tool masked_stencil_tool.cpp)
target_link_libraries(masked_stencil_tool MOAB)
set(MASKED_STENCIL_TOOL_EXE ${EXECUTABLE_OUTPUT_PATH}/masked_stencil_tool)

# Each (source, target) pair is partitioned once PER RANK COUNT, into exactly that many parts.
#
# Sharing one 12-part file across every rank count was tried and reverted: READ_PART gives a
# rank a contiguous block of partition sets, and the coverage computation takes ONE bounding box
# per rank, so a rank holding 6 of 12 RCB parts gets a box around their union. Measured on
# rll90 (exp/part_boxes.cpp): at np2 that box contains 80.8% of the source cells for a rank
# owning 50% of them, against ~53% for a real 2-part RCB -- 1.34x the coverage work of a
# perfect decomposition, versus 1.10x at np12. Three np2 remaps timed out. One part per rank is
# also what a production run looks like.
#
# The concern that motivated sharing -- that the parallel run must read the same mesh the serial
# run reads -- is handled by proof instead: mbcmpfiles --check_coords runs after every partition
# test and fails on any bitwise coordinate difference from the original.

# Working directory for test outputs (per-build, not committed)
set(MBTEMPEST_TEST_DIR ${CMAKE_CURRENT_BINARY_DIR}/work)
file(MAKE_DIRECTORY ${MBTEMPEST_TEST_DIR})

# Baseline directory (golden reference files)
set(MBTEMPEST_BASELINE_DIR ${CMAKE_CURRENT_BINARY_DIR}/baselines)
file(MAKE_DIRECTORY ${MBTEMPEST_BASELINE_DIR})

# Mesh file directory (from unittest data)
set(MESH_DIR ${MOAB_ABSSRC_DIR}/MeshFiles/unittest)

# Pre-existing mesh files in MOAB h5m format (examples/advanced/)
set(EXAMPLE_MESH_DIR ${MOAB_ABSSRC_DIR}/examples/advanced)

# External data directory (already set up by top-level CMakeLists.txt)
if(DEFINED EXT_DATA_DIR)
  set(MBTEMPEST_EXT_MESH_DIR ${EXT_DATA_DIR})
endif()

# recMeshOcn.h5m is an ocean mesh with a coastline, shipped with the unit-test meshes. It is
# linked in by name, like the base meshes below, so that the partition steps can name it:
# mbpart writes its output beside its input, and a record that names a file outside the work
# directory cannot be replayed from the manifest.
if(EXISTS ${MESH_DIR}/recMeshOcn.h5m)
  execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink
    ${MESH_DIR}/recMeshOcn.h5m
    ${MBTEMPEST_TEST_DIR}/recMeshOcn.h5m)
endif()

# ==============================================================================
# Download golden reference files when not generating baselines
# ==============================================================================

# Baseline tarball URL and integrity check
set(MBTEMPEST_BASELINE_URL
  "https://web.cels.anl.gov/projects/sigma/downloads/regression_baseline"
  CACHE STRING "URL prefix for downloading mbtempest regression baselines")
set(MBTEMPEST_BASELINE_TARBALL "gold_mbtempest_baselines_v4.tar.gz")
set(MBTEMPEST_BASELINE_SHA256  "a0d76b62136798fe0bcb992c25ae8ef56a9fd9d70a30f8201e558342369c5a1a")

# Download and extract baselines at configure time if not generating and not already present
if(NOT MOAB_MBTEMPEST_GENERATE_BASELINES)
  set(_baseline_archive ${MBTEMPEST_BASELINE_DIR}/${MBTEMPEST_BASELINE_TARBALL})
  # Check if baselines are already extracted. The sentinel is one of the base meshes, not a gold
  # map: a tree that already holds an older tarball has the gold maps but none of the meshes
  # they were computed from, and testing for a gold map would leave it on the regenerated
  # meshes forever.
  if(NOT EXISTS "${MBTEMPEST_BASELINE_DIR}/rll90.h5m")
    message(STATUS "Downloading mbtempest regression baselines...")
    # The hash is verified after the fact rather than with EXPECTED_HASH: on a failed download
    # EXPECTED_HASH raises a hard CMake error ("cannot compute hash on failed download") before
    # the STATUS check below can turn it into a warning, which makes the whole project
    # unconfigurable on a machine with no route to the baseline server -- even though the
    # serial-vs-parallel comparisons need no baselines at all.
    file(DOWNLOAD
      "${MBTEMPEST_BASELINE_URL}/${MBTEMPEST_BASELINE_TARBALL}"
      "${_baseline_archive}"
      STATUS _dl_status
      SHOW_PROGRESS
    )
    list(GET _dl_status 0 _dl_code)
    if(_dl_code EQUAL 0)
      file(SHA256 "${_baseline_archive}" _dl_hash)
      if(NOT _dl_hash STREQUAL MBTEMPEST_BASELINE_SHA256 AND NOT _dl_hash STREQUAL "${MBTEMPEST_BASELINE_SHA256}")
        message(WARNING "Baseline archive hash mismatch:\n"
                "  expected ${MBTEMPEST_BASELINE_SHA256}\n"
                "  got      ${_dl_hash}\n"
                "  Discarding the download; baseline comparison tests will fail.")
        file(REMOVE "${_baseline_archive}")
        set(_dl_code 1)
      endif()
    endif()
    if(NOT _dl_code EQUAL 0)
      list(GET _dl_status 1 _dl_msg)
      message(WARNING "Failed to download baselines: ${_dl_msg}\n"
              "  Gold (baseline) comparison tests will fail; every other test, including the\n"
              "  serial-vs-parallel comparisons, is unaffected.\n"
              "  Generate locally with: cmake -DMOAB_MBTEMPEST_GENERATE_BASELINES=ON ..")
    else()
      message(STATUS "Extracting baselines to ${MBTEMPEST_BASELINE_DIR}")
      execute_process(
        COMMAND ${CMAKE_COMMAND} -E tar xzf ${_baseline_archive}
        WORKING_DIRECTORY ${MBTEMPEST_BASELINE_DIR}
      )
    endif()
  endif()
endif()

# Link the four base meshes into the working directory. This runs after the baseline download
# because the tarball ships these meshes alongside the gold maps, and that copy is preferred:
# a gold map is only meaningful against the mesh it was computed from. TempestRemap's own
# generators evaluate cos/sin per node and the last bit of that follows the platform, so the
# "same" mesh generated on another machine differs by ~3e-16 per coordinate. The conservative
# kernels absorb that, but invdist and the bilinear family make a discrete choice per
# quadrature point (a kd-tree nearest face, a dual stencil) where one flipped tie moves a whole
# weight: regenerating locally took those maps from bitwise equal to 4e-2 away from the golds.
#
# Failing that, a checkout that ships them under examples/advanced is used, and only a tree
# with neither falls back to generating them (MBTEMPEST_MESHES_TO_GENERATE further down) --
# which keeps every decomposition test working in a clone with no mesh data at all, at the cost
# of the gold comparisons for the tie-breaking kernels.
set(MBTEMPEST_MESHES_TO_GENERATE)
foreach(meshfile ne30.h5m ico30.h5m icod30.h5m rll90.h5m)
  set(_mbt_mesh_src)
  if(EXISTS ${MBTEMPEST_BASELINE_DIR}/${meshfile})
    set(_mbt_mesh_src ${MBTEMPEST_BASELINE_DIR}/${meshfile})
  elseif(EXISTS ${EXAMPLE_MESH_DIR}/${meshfile})
    set(_mbt_mesh_src ${EXAMPLE_MESH_DIR}/${meshfile})
  endif()
  if(_mbt_mesh_src)
    execute_process(COMMAND ${CMAKE_COMMAND} -E create_symlink
      ${_mbt_mesh_src}
      ${MBTEMPEST_TEST_DIR}/${meshfile})
  else()
    list(APPEND MBTEMPEST_MESHES_TO_GENERATE ${meshfile})
  endif()
endforeach()

# ==============================================================================
# Helper macros
# ==============================================================================

# Tests that read ne30/ico30/icod30/rll90.h5m must not start before those files exist. When the
# checkout ships them they are symlinked at configure time and there is nothing to wait for;
# when they are generated by mbtempest_gen_* tests instead, a CTest fixture is what enforces the
# ordering. Plain DEPENDS would not: under `ctest -j` an unrelated test is free to start
# immediately, which is exactly how a full parallel run fails with "rll90.h5m: No such file".
# A fixture also makes `ctest -R <single test>` pull in the generation step automatically.
set(MBTEMPEST_MESH_FIXTURE "mbtempest_base_meshes")

# Attach the fixture requirement to a test unless it is one of the generators itself. The
# TEST guard matters: the MPI and partition macros below add nothing at all when MPI or Zoltan
# is missing, and set_tests_properties on an absent test is a hard configure error.
# Turn a DEPENDS relation into a CTest fixture.
#
# DEPENDS only *orders* two tests that are both in the run; it does not pull the producer in.
# So `ctest -R <one remap>` ran without its partitioned inputs, and `ctest -R compare` compared
# whatever maps happened to be on disk from an earlier build. A fixture does pull the producer
# in, and is also what makes `ctest -j` safe: every producer of a file this test reads is
# guaranteed to have finished. Each producer becomes the setup of a fixture named after itself,
# and each consumer requires those fixtures in addition to keeping DEPENDS for the ordering.
# Every file a test writes into the work directory is claimed here, and the end of this file
# refuses to configure if any file has two writers. Two tests writing one file under ctest -j
# is a race that presents as something else entirely -- "mbpart did not produce", a segfault in
# READ_PART, "Failed to open element group" from two parallel HDF5 writers -- and it has
# slipped through hand-checking twice. The generator argument (-f for mbtempest, OUTPUT_* for
# mbpart) is the only place the name appears, so claim it there.
# Record one step of the suite in a build-system-independent manifest.
#
# Every registration macro appends its step here and the manifest is written at the end of this
# file, as a build-system-independent description of what the suite runs: steps in registration
# order, which is a topological order of the dependencies. It is an artefact of the build tree
# and reflects THIS configuration -- a build without MPI or without downloaded baselines
# registers fewer steps and so writes a shorter manifest. Replaying it from another harness
# (autotools `make check` has no CTest) would need the steps to be recorded unconditionally
# and the replayer to skip what the configuration cannot run; neither exists yet.
#
# Fields are separated by '|'; paths are relative to the work directory, except a baseline,
# which is written under @BASELINE@/ so the replayer can skip it when no golds were downloaded.
#
# A block whose steps depend on the machine it is configured on (the high-rank case below, sized
# to the core count) sets MBT_RECORD_SUSPENDED around itself. Its steps then run under CTest
# only: recording them would make the committed manifest differ from one machine to the next
# and fail mbtempest_manifest_in_sync everywhere but where the copy was generated.
macro(_mbt_record line)
  if(NOT MBT_RECORD_SUSPENDED)
  string(REPLACE "${MBTEMPEST_TEST_DIR}/" "" _mbt_rec "${line}")
  string(REPLACE "${MBTEMPEST_BASELINE_DIR}/" "@BASELINE@/" _mbt_rec "${_mbt_rec}")
  string(REPLACE "${MESH_DIR}/" "@MESHDIR@/" _mbt_rec "${_mbt_rec}")
  string(REPLACE ";" " " _mbt_rec "${_mbt_rec}")
  set_property(GLOBAL APPEND PROPERTY MBT_MANIFEST "${_mbt_rec}")
  endif()
endmacro()

macro(_mbt_claim_output tname fname)
  if(NOT "${fname}" STREQUAL "")
    get_property(_mbt_prev GLOBAL PROPERTY "MBT_WRITER_OF_${fname}")
    if(_mbt_prev AND NOT "${_mbt_prev}" STREQUAL "${tname}")
      message(FATAL_ERROR "mbtempest regression: '${fname}' is written by both '${_mbt_prev}' and '${tname}'. "
                          "Every generated file must have exactly one writer.")
    endif()
    set_property(GLOBAL PROPERTY "MBT_WRITER_OF_${fname}" "${tname}")
  endif()
endmacro()

# Claim the -f argument of an mbtempest invocation (the map it writes), if any.
macro(_mbt_claim_map_output tname args)
  set(_mbt_next_is_f FALSE)
  foreach(_a ${args})
    if(_mbt_next_is_f)
      _mbt_claim_output(${tname} "${_a}")
      set(_mbt_next_is_f FALSE)
    elseif("${_a}" STREQUAL "-f")
      set(_mbt_next_is_f TRUE)
    endif()
  endforeach()
endmacro()

macro(_mbt_link_deps tname deps)
  if(TEST ${tname})
    set(_mbt_fx "")
    # A macro argument is substituted textually, not bound as a variable, so it must be
    # expanded directly here -- `IN LISTS deps` silently iterates nothing.
    foreach(_d ${deps})
      if(TEST ${_d})
        set_property(TEST ${_d} APPEND PROPERTY FIXTURES_SETUP "fx_${_d}")
        list(APPEND _mbt_fx "fx_${_d}")
      endif()
    endforeach()
    if(_mbt_fx)
      set_property(TEST ${tname} APPEND PROPERTY FIXTURES_REQUIRED "${_mbt_fx}")
    endif()
  endif()
endmacro()

macro(_mbt_require_meshes tname)
  if(TEST ${tname} AND NOT ${tname} MATCHES "^mbtempest_gen_")
    set_tests_properties(${tname} PROPERTIES FIXTURES_REQUIRED "${MBTEMPEST_MESH_FIXTURE}")
  endif()
endmacro()

# Add a serial mbtempest test (runs through mpirun -np 1 when MPI is available,
# since mbtempest is MPI-linked and h5m files require parallel HDF5 reader)
# Usage: add_mbtempest_test(NAME test_name ARGS ... LABELS ... [DEPENDS ...])
macro(add_mbtempest_test)
  cmake_parse_arguments(MT "NORECORD" "NAME" "ARGS;LABELS;DEPENDS" ${ARGN})
  if(MOAB_HAVE_MPI AND MPI_FOUND)
    add_test(NAME ${MT_NAME}
      COMMAND ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 1
              ${MPIEXEC_PREFLAGS} ${MBTEMPEST_EXE} ${MT_ARGS} ${MPIEXEC_POSTFLAGS}
      WORKING_DIRECTORY ${MBTEMPEST_TEST_DIR}
    )
  else()
    add_test(NAME ${MT_NAME}
      COMMAND ${MBTEMPEST_EXE} ${MT_ARGS}
      WORKING_DIRECTORY ${MBTEMPEST_TEST_DIR}
    )
  endif()
  set_tests_properties(${MT_NAME} PROPERTIES
    LABELS "mbtempest;${MT_LABELS}"
    TIMEOUT 300
  )
  if(MT_DEPENDS)
    set_tests_properties(${MT_NAME} PROPERTIES
      DEPENDS "${MT_DEPENDS}"
    )
  endif()
  _mbt_require_meshes(${MT_NAME})
  _mbt_link_deps(${MT_NAME} "${MT_DEPENDS}")
  _mbt_claim_map_output(${MT_NAME} "${MT_ARGS}")
  if(NOT MT_NORECORD)
    if("${MT_LABELS}" MATCHES "mbtempest_gen")
      _mbt_record("MESH|${MT_NAME}|${MT_ARGS}")
    else()
      _mbt_record("SERIAL|${MT_NAME}|${MT_ARGS}")
    endif()
  endif()
endmacro()

# Add a parallel mbtempest test (MPI)
# Usage: add_mbtempest_mpi_test(NAME test_name NPROCS n ARGS ... LABELS ... [DEPENDS ...])
macro(add_mbtempest_mpi_test)
  cmake_parse_arguments(MT "" "NAME;NPROCS" "ARGS;LABELS;DEPENDS" ${ARGN})
  if(MOAB_HAVE_MPI AND MPI_FOUND)
    add_test(NAME ${MT_NAME}
      COMMAND ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} ${MT_NPROCS}
              ${MPIEXEC_PREFLAGS} ${MBTEMPEST_EXE} ${MT_ARGS} ${MPIEXEC_POSTFLAGS}
      WORKING_DIRECTORY ${MBTEMPEST_TEST_DIR}
    )
    set_tests_properties(${MT_NAME} PROPERTIES
      LABELS "mbtempest;mbtempest_parallel;${MT_LABELS}"
      TIMEOUT 600
      PROCESSORS ${MT_NPROCS}
    )
    if(MT_DEPENDS)
      set_tests_properties(${MT_NAME} PROPERTIES
        DEPENDS "${MT_DEPENDS}"
      )
    endif()
  endif()
  _mbt_require_meshes(${MT_NAME})
  _mbt_link_deps(${MT_NAME} "${MT_DEPENDS}")
  _mbt_claim_map_output(${MT_NAME} "${MT_ARGS}")
  _mbt_record("MPI|${MT_NAME}|${MT_NPROCS}|${MT_ARGS}")
endmacro()

# Add a map comparison test using mbcmpmaps
# Usage: add_map_compare_test(NAME test_name MAP1 file1 MAP2 file2 TOL tolerance
#                             [RELTOL r] [DEPENDS ...])
macro(add_map_compare_test)
  cmake_parse_arguments(MC "CHECK_FIELDS;RELAXED" "NAME;MAP1;MAP2;TOL;RELTOL" "LABELS;DEPENDS" ${ARGN})
  # CHECK_FIELDS also holds area_a/b, frac_a/b and the coordinate arrays to the tolerance.
  # Without it only the weight matrix is compared, so a map whose areas or fractions differ
  # still passes -- which is not what "bit-for-bit" should mean for a serial-vs-parallel test.
  set(MC_EXTRA_ARGS "")
  if(MC_CHECK_FIELDS)
    set(MC_EXTRA_ARGS -a)
  endif()
  # TOL 0.0 means 0.0. This used to be silently coerced to 1e-12 for every test whose name
  # matched "_serial_vs_", on the grounds that MPI reductions may reorder summation -- but
  # making the map independent of the decomposition is the whole point of that ordering work,
  # so the blanket exemption hid exactly the class of defect these comparisons exist to catch
  # (a seam vertex that moved by 2.4e-16 between two rank counts went unnoticed for months).
  #
  # A test that genuinely cannot be bitwise should say so for itself by passing RELAXED, which
  # keeps the old 1e-12. That way the exemption is visible in the test that needs it rather
  # than applied to a whole naming convention.
  set(_mc_tol "${MC_TOL}")
  if(MC_RELAXED AND MC_TOL STREQUAL "0.0")
    set(_mc_tol 1e-12)
  endif()
  # RELTOL bounds ||W1-W2||/||W1|| instead of ||W1-W2||. An absolute bound is a different bound
  # per map -- the norm accumulates over every nonzero, so the same few-ulp-per-weight agreement
  # reads as 1e-12 on a 38k-entry map and 1e-11 on a 3.8M-entry one, and the gold comparisons of
  # the largest maps failed on nothing worse than a change of compiler. The relative measure is
  # size-independent, so one number holds across the suite without going slack on the small maps.
  set(_mc_rel_args "")
  set(_mc_reltol "")
  if(MC_RELTOL)
    set(_mc_rel_args -r ${MC_RELTOL})
    set(_mc_reltol "${MC_RELTOL}")
  endif()
  # Skip the comparison when a test it depends on was never registered: the MPI and partition
  # macros add nothing without MPI or Zoltan, so in a serial build every serial-vs-parallel
  # compare would otherwise fail on a map file that nothing in this build can produce.
  # (A guard, not return() -- this is a macro, so return() would abort the whole file.)
  set(_mc_skip FALSE)
  foreach(_mc_dep ${MC_DEPENDS})
    if(_mc_dep AND NOT TEST ${_mc_dep})
      set(_mc_skip TRUE)
    endif()
  endforeach()
  if(NOT _mc_skip)
    add_test(NAME ${MC_NAME}
      COMMAND ${MBCMPMAPS_EXE} -i ${MC_MAP1} -j ${MC_MAP2} -t ${_mc_tol} ${_mc_rel_args} ${MC_EXTRA_ARGS}
      WORKING_DIRECTORY ${MBTEMPEST_TEST_DIR}
    )
    set_tests_properties(${MC_NAME} PROPERTIES
      LABELS "mbtempest;mbtempest_verify;${MC_LABELS}"
      TIMEOUT 120
    )
    if(MC_DEPENDS)
      set_tests_properties(${MC_NAME} PROPERTIES
        DEPENDS "${MC_DEPENDS}"
      )
    endif()
  endif()
  _mbt_link_deps(${MC_NAME} "${MC_DEPENDS}")
  set(_mc_fields 0)
  if(MC_CHECK_FIELDS)
    set(_mc_fields 1)
  endif()
  # reltol goes before the two paths: the replayer reads map2 as "the rest of the line", so a
  # field appended after it would be swallowed into the filename.
  _mbt_record("CMPMAP|${MC_NAME}|${_mc_tol}|${_mc_fields}|${_mc_reltol}|${MC_MAP1}|${MC_MAP2}")
endmacro()

# Add a mesh/tag comparison test using mbcmpfiles
# Usage: add_file_compare_test(NAME test_name FILE1 f1 FILE2 f2 [TAG tag] [DIM d] [DEPENDS ...])
macro(add_file_compare_test)
  cmake_parse_arguments(FC "" "NAME;FILE1;FILE2;TAG;DIM" "LABELS;DEPENDS" ${ARGN})
  set(_fc_args -i ${FC_FILE1} -j ${FC_FILE2})
  if(FC_TAG)
    list(APPEND _fc_args -n ${FC_TAG})
  endif()
  if(FC_DIM)
    list(APPEND _fc_args -d ${FC_DIM})
  endif()
  add_test(NAME ${FC_NAME}
    COMMAND ${MBCMPFILES_EXE} ${_fc_args}
    WORKING_DIRECTORY ${MBTEMPEST_TEST_DIR}
  )
  set_tests_properties(${FC_NAME} PROPERTIES
    LABELS "mbtempest;mbtempest_verify;${FC_LABELS}"
    TIMEOUT 120
  )
  if(FC_DEPENDS)
    set_tests_properties(${FC_NAME} PROPERTIES
      DEPENDS "${FC_DEPENDS}"
    )
  endif()
  _mbt_link_deps(${FC_NAME} "${FC_DEPENDS}")
  set(_fc_extra "")
  if(FC_TAG)
    set(_fc_extra "${_fc_extra}-n ${FC_TAG} ")
  endif()
  if(FC_DIM)
    set(_fc_extra "${_fc_extra}-d ${FC_DIM}")
  endif()
  _mbt_record("CMPFILE|${FC_NAME}|${_fc_extra}|${FC_FILE1}|${FC_FILE2}")
endmacro()

# The gold maps are the only distributed reference, and they are compared across compilers,
# libms and architectures. That comparison is relative -- ||W1-W2||/||W1|| -- not absolute:
# agreement is per weight, while ||W1-W2|| accumulates over every nonzero, so a fixed absolute
# bound is a different bound per map (at 1e-12 the same few-ulp agreement passed on a
# 38k-entry map and failed on a 3.8M-entry one). Parallel maps are not compared to a gold at
# all; they are compared to their own serial run at tolerance 0, which is a stronger statement
# and needs no baseline.
#
# Two bounds, because the families do not agree to the same number. Measured on x86-64/gcc
# against the arm64/clang golds, with the shipped meshes so both sides see identical input:
#
#   cubed-sphere/RLL FV-FV   none 7.0e-15, bilin 6.6e-16, delaunay 8.4e-16,
#                            intbilin 3.1e-15, invdist 3.4e-15   (32 tests, all pass at 1e-14)
#   icosahedral FV-FV        ne30_ico30 1.0e-14, ico30_ne30 1.3e-14, ne30_icod30_o4 4.1e-14
#   SE/GLL                   cgll_cgll 8.0e-15, cgll_fv 1.0e-14, fv_cgll 1.6e-14,
#                            volumetric 6.4e-14
#
# Neither residual is mesh provenance: both are there with a bit-identical input mesh. They are
# the kernels' own arithmetic -- an icosahedral overlap takes more intersection work per weight
# than a lat-lon one, and the GLL assembly sums nodal contributions in an order the platform
# decides. So the quadrilateral FV maps hold to 1e-14 and the two families that genuinely
# cannot get there are named, rather than slackening all 35 tests to the worst case.
set(MBTEMPEST_GOLD_RELTOL_FV    1e-14)
set(MBTEMPEST_GOLD_RELTOL_LOOSE 1e-13)

# Conditionally copy output as baseline or compare against baseline
# Usage: add_baseline_test(NAME test_name OUTPUT output_file BASELINE baseline_name
#                          [TOL rel_tol] DEPENDS dep)
# TOL is optional: without it the bound is chosen from the name, GLL or FV.
macro(add_baseline_test)
  cmake_parse_arguments(BL "" "NAME;OUTPUT;BASELINE;TOL" "LABELS;DEPENDS" ${ARGN})
  if(NOT BL_TOL)
    if(BL_NAME MATCHES "cgll|dgll|volumetric|ico")
      set(BL_TOL ${MBTEMPEST_GOLD_RELTOL_LOOSE})
    else()
      set(BL_TOL ${MBTEMPEST_GOLD_RELTOL_FV})
    endif()
  endif()
  if(MOAB_MBTEMPEST_GENERATE_BASELINES)
    # In generate mode: copy the output as the new baseline
    add_test(NAME ${BL_NAME}
      COMMAND ${CMAKE_COMMAND} -E copy
        ${MBTEMPEST_TEST_DIR}/${BL_OUTPUT}
        ${MBTEMPEST_BASELINE_DIR}/${BL_BASELINE}
      WORKING_DIRECTORY ${MBTEMPEST_TEST_DIR}
    )
    set_tests_properties(${BL_NAME} PROPERTIES
      LABELS "mbtempest;mbtempest_baseline;${BL_LABELS}"
      TIMEOUT 30
    )
  else()
    # In verify mode: compare output against baseline
    add_map_compare_test(NAME ${BL_NAME}
      MAP1 ${MBTEMPEST_BASELINE_DIR}/${BL_BASELINE}
      MAP2 ${MBTEMPEST_TEST_DIR}/${BL_OUTPUT}
      TOL -1
      RELTOL ${BL_TOL}
      LABELS "${BL_LABELS}"
    )
    # A missing baseline is a missing reference, not a regression. Marking the test DISABLED
    # reports it as "not run" instead of burying real failures under ~50 red lines when the
    # baseline server is unreachable.
    if(TEST ${BL_NAME} AND NOT EXISTS ${MBTEMPEST_BASELINE_DIR}/${BL_BASELINE})
      set_tests_properties(${BL_NAME} PROPERTIES DISABLED TRUE)
    endif()
  endif()
  if(BL_DEPENDS AND TEST ${BL_NAME})
    set_tests_properties(${BL_NAME} PROPERTIES
      DEPENDS "${BL_DEPENDS}"
    )
  endif()
  _mbt_link_deps(${BL_NAME} "${BL_DEPENDS}")
endmacro()

# Add a mesh partitioning test using mbpart with --inferred for co-partitioning
# Usage: add_partition_test(NAME test_name NPROCS n TARGET tgt.h5m SOURCE src.h5m
#                           OUTPUT_TARGET tgt_pN.h5m [SCALE_SPHERE] [DEPENDS ...])
# SCALE_SPHERE adds mbpart --scale_sphere; the fidelity tests then check it leaves the meshes intact.
macro(add_partition_test)
  cmake_parse_arguments(PT "SCALE_SPHERE" "NAME;NPROCS;TARGET;SOURCE;OUTPUT_TARGET;OUTPUT_INFERRED" "LABELS;DEPENDS" ${ARGN})
  # Every partition ever registered, so a case can ask whether the pair it needs at this rank
  # count already exists. `if(TEST ...)` cannot answer that: without MPI or Zoltan this macro
  # registers no test at all, and the same partition would then be re-registered per case.
  set_property(GLOBAL APPEND PROPERTY MBT_PARTITIONS ${PT_NAME})
  if(MOAB_HAVE_MPI AND MPI_FOUND AND MOAB_HAVE_ZOLTAN)
    add_test(NAME ${PT_NAME}
      COMMAND ${CMAKE_COMMAND}
              -DMBPART=${MBPART_EXE} -DNPROCS=${PT_NPROCS}
              -DTARGET=${PT_TARGET} -DOUTPUT_TARGET=${PT_OUTPUT_TARGET}
              -DSOURCE=${PT_SOURCE} -DOUTPUT_INFERRED=${PT_OUTPUT_INFERRED}
              -DSCALE_SPHERE=${PT_SCALE_SPHERE}
              -DWORKDIR=${MBTEMPEST_TEST_DIR}
              -P ${CMAKE_CURRENT_SOURCE_DIR}/run_partition.cmake
      WORKING_DIRECTORY ${MBTEMPEST_TEST_DIR}
    )
    set_tests_properties(${PT_NAME} PROPERTIES
      LABELS "mbtempest;mbtempest_partition;${PT_LABELS}"
      TIMEOUT 120
    )
    if(PT_DEPENDS)
      set_tests_properties(${PT_NAME} PROPERTIES
        DEPENDS "${PT_DEPENDS}"
      )
    endif()
    # The partitioned copies must be the same mesh, to the bit, as the files the serial run
    # reads: a serial-vs-parallel compare on perturbed inputs measures the perturbation, not
    # the decomposition (mbpart --scale_sphere used to move ~20% of the coordinates by an ulp).
    if(MOAB_HAVE_HDF5)
      add_test(NAME ${PT_NAME}_target_fidelity
        COMMAND ${MBCMPFILES_EXE} -c -p ${PT_NPROCS} -i ${PT_TARGET} -j ${PT_OUTPUT_TARGET}
        WORKING_DIRECTORY ${MBTEMPEST_TEST_DIR})
      add_test(NAME ${PT_NAME}_source_fidelity
        COMMAND ${MBCMPFILES_EXE} -c -p ${PT_NPROCS} -i ${PT_SOURCE} -j ${PT_OUTPUT_INFERRED}
        WORKING_DIRECTORY ${MBTEMPEST_TEST_DIR})
      set_tests_properties(${PT_NAME}_target_fidelity ${PT_NAME}_source_fidelity PROPERTIES
        LABELS "mbtempest;mbtempest_partition;mbtempest_fidelity"
        DEPENDS "${PT_NAME}"
        TIMEOUT 120)
      _mbt_require_meshes(${PT_NAME}_target_fidelity)
      _mbt_require_meshes(${PT_NAME}_source_fidelity)
      _mbt_link_deps(${PT_NAME}_target_fidelity "${PT_NAME}")
      _mbt_link_deps(${PT_NAME}_source_fidelity "${PT_NAME}")
    endif()
  endif()
  _mbt_require_meshes(${PT_NAME})
  _mbt_link_deps(${PT_NAME} "${PT_DEPENDS}")
  _mbt_claim_output(${PT_NAME} "${PT_OUTPUT_TARGET}")
  _mbt_claim_output(${PT_NAME} "${PT_OUTPUT_INFERRED}")
  _mbt_record("PART|${PT_NAME}|${PT_NPROCS}|${PT_TARGET}|${PT_SOURCE}|${PT_OUTPUT_TARGET}|${PT_OUTPUT_INFERRED}")
  _mbt_record("CMPFILE|${PT_NAME}_target_fidelity|-c -p ${PT_NPROCS}|${PT_TARGET}|${PT_OUTPUT_TARGET}")
  _mbt_record("CMPFILE|${PT_NAME}_source_fidelity|-c -p ${PT_NPROCS}|${PT_SOURCE}|${PT_OUTPUT_INFERRED}")
endmacro()

# ==============================================================================
# Category 1: Mesh Generation Tests
# ==============================================================================

# Cubed-Sphere meshes
add_mbtempest_test(NAME mbtempest_gen_cs5
  ARGS -t 0 -r 5 -f cs5.h5m
  LABELS "mbtempest_gen")

add_mbtempest_test(NAME mbtempest_gen_cs10
  ARGS -t 0 -r 10 -f cs10.h5m
  LABELS "mbtempest_gen"
  DEPENDS mbtempest_gen_cs5)

add_mbtempest_test(NAME mbtempest_gen_cs25
  ARGS -t 0 -r 25 -f cs25.h5m
  LABELS "mbtempest_gen"
  DEPENDS mbtempest_gen_cs10)

# RLL (regular lat-lon) meshes
add_mbtempest_test(NAME mbtempest_gen_rll5
  ARGS -t 1 -r 5 -f rll5.h5m
  LABELS "mbtempest_gen")

add_mbtempest_test(NAME mbtempest_gen_rll10
  ARGS -t 1 -r 10 -f rll10.h5m
  LABELS "mbtempest_gen"
  DEPENDS mbtempest_gen_rll5)

add_mbtempest_test(NAME mbtempest_gen_rll25
  ARGS -t 1 -r 25 -f rll25.h5m
  LABELS "mbtempest_gen"
  DEPENDS mbtempest_gen_rll10)

# Icosahedral meshes
add_mbtempest_test(NAME mbtempest_gen_ico5
  ARGS -t 2 -r 5 -f ico5.h5m
  LABELS "mbtempest_gen")

add_mbtempest_test(NAME mbtempest_gen_ico5_dual
  ARGS -t 2 -r 5 -d -f icod5.h5m
  LABELS "mbtempest_gen"
  DEPENDS mbtempest_gen_ico5)

add_mbtempest_test(NAME mbtempest_gen_ico10
  ARGS -t 2 -r 10 -f ico10.h5m
  LABELS "mbtempest_gen"
  DEPENDS mbtempest_gen_ico5_dual)

add_mbtempest_test(NAME mbtempest_gen_ico10_dual
  ARGS -t 2 -r 10 -d -f icod10.h5m
  LABELS "mbtempest_gen"
  DEPENDS mbtempest_gen_ico10)

# The four meshes the Category 1-3 remap tests use. Generated only when the checkout does not
# ship them (see MBTEMPEST_MESHES_TO_GENERATE above), so a clone with no external mesh data can
# still run the whole matrix -- including the serial-vs-parallel comparisons, which need no
# baselines either.
set(_mbt_gen_ne30   -t 0 -r 30 -f ne30.h5m)
set(_mbt_gen_rll90  -t 1 -r 90 -f rll90.h5m)
set(_mbt_gen_ico30  -t 2 -r 30 -f ico30.h5m)
set(_mbt_gen_icod30 -t 2 -r 30 -d -f icod30.h5m)
# Recorded for every base mesh, not only the ones this checkout has to generate: whether they
# are symlinked from examples/advanced or built by mbtempest is a property of the tree, and the
# manifest has to describe the suite itself. The replayer skips a MESH step whose output exists.
foreach(meshfile ne30.h5m rll90.h5m ico30.h5m icod30.h5m)
  string(REPLACE ".h5m" "" _mbt_base ${meshfile})
  _mbt_record("MESH|mbtempest_gen_${_mbt_base}|${_mbt_gen_${_mbt_base}}")
endforeach()

foreach(meshfile ${MBTEMPEST_MESHES_TO_GENERATE})
  string(REPLACE ".h5m" "" _mbt_base ${meshfile})
  add_mbtempest_test(NAME mbtempest_gen_${_mbt_base} NORECORD
    ARGS ${_mbt_gen_${_mbt_base}}
    LABELS "mbtempest_gen"
    DEPENDS "")
  set_tests_properties(mbtempest_gen_${_mbt_base} PROPERTIES
    FIXTURES_SETUP "${MBTEMPEST_MESH_FIXTURE}")
endforeach()

# ==============================================================================
# SE Mesh Preparation: generate CS meshes with GLL DOF tags for SE tests
# ==============================================================================
# Step 1: Generate TempestRemap .g meshes (these are Exodus format)
# Step 2: Convert to MOAB h5m with GLOBAL_DOFS tag via mbconvert -B
#
# Note: mbconvert -B with -r N only works for CS meshes (GLL DOF numbering).
# DGLL tests are currently unsupported because DGLL needs per-element DOF
# numbering which mbconvert does not yet generate.
# ==============================================================================

set(MBCONVERT_EXE ${EXECUTABLE_OUTPUT_PATH}/mbconvert)

# Generate CS30 .g mesh for SE source/target
add_mbtempest_test(NAME mbtempest_se_gen_cs30
  ARGS -t 0 -r 30 -f ne30_se.g
  LABELS "mbtempest_gen;mbtempest_se_prep")

# Generate CS25 .g mesh for SE-SE target
add_mbtempest_test(NAME mbtempest_se_gen_cs25
  ARGS -t 0 -r 25 -f ne25_se.g
  LABELS "mbtempest_gen;mbtempest_se_prep"
  DEPENDS mbtempest_se_gen_cs30)

# Convert CS30 with order 4 DOFs
add_test(NAME mbtempest_se_convert_cs30_o4
  COMMAND ${MBCONVERT_EXE} -B ne30_se.g ne30_se_o4.h5m -i GLOBAL_DOFS -r 4
  WORKING_DIRECTORY ${MBTEMPEST_TEST_DIR})
_mbt_record("CONVERT|mbtempest_se_convert_cs30_o4|-B ne30_se.g ne30_se_o4.h5m -i GLOBAL_DOFS -r 4")
set_tests_properties(mbtempest_se_convert_cs30_o4 PROPERTIES
  LABELS "mbtempest;mbtempest_se_prep"
  TIMEOUT 60
  DEPENDS mbtempest_se_gen_cs30)
_mbt_link_deps(mbtempest_se_convert_cs30_o4 mbtempest_se_gen_cs30)

# Convert CS30 with order 2 DOFs
add_test(NAME mbtempest_se_convert_cs30_o2
  COMMAND ${MBCONVERT_EXE} -B ne30_se.g ne30_se_o2.h5m -i GLOBAL_DOFS -r 2
  WORKING_DIRECTORY ${MBTEMPEST_TEST_DIR})
_mbt_record("CONVERT|mbtempest_se_convert_cs30_o2|-B ne30_se.g ne30_se_o2.h5m -i GLOBAL_DOFS -r 2")
set_tests_properties(mbtempest_se_convert_cs30_o2 PROPERTIES
  LABELS "mbtempest;mbtempest_se_prep"
  TIMEOUT 60
  DEPENDS mbtempest_se_gen_cs30)
_mbt_link_deps(mbtempest_se_convert_cs30_o2 mbtempest_se_gen_cs30)

# Convert CS25 with order 4 DOFs (for SE-SE tests)
add_test(NAME mbtempest_se_convert_cs25_o4
  COMMAND ${MBCONVERT_EXE} -B ne25_se.g ne25_se_o4.h5m -i GLOBAL_DOFS -r 4
  WORKING_DIRECTORY ${MBTEMPEST_TEST_DIR})
_mbt_record("CONVERT|mbtempest_se_convert_cs25_o4|-B ne25_se.g ne25_se_o4.h5m -i GLOBAL_DOFS -r 4")
set_tests_properties(mbtempest_se_convert_cs25_o4 PROPERTIES
  LABELS "mbtempest;mbtempest_se_prep"
  TIMEOUT 60
  DEPENDS mbtempest_se_gen_cs25)
_mbt_link_deps(mbtempest_se_convert_cs25_o4 mbtempest_se_gen_cs25)
# Convert CS25 with order 2 DOFs (for order-2 SE-SE tests). Mixed orders on one map are not
# possible: the two files carry GLOBAL_DOFS/DGLOBAL_DOFS of different lengths and MOAB has one
# type per tag name, so the second file fails to load.
add_test(NAME mbtempest_se_convert_cs25_o2
  COMMAND ${MBCONVERT_EXE} -B ne25_se.g ne25_se_o2.h5m -i GLOBAL_DOFS -r 2
  WORKING_DIRECTORY ${MBTEMPEST_TEST_DIR})
_mbt_record("CONVERT|mbtempest_se_convert_cs25_o2|-B ne25_se.g ne25_se_o2.h5m -i GLOBAL_DOFS -r 2")
set_tests_properties(mbtempest_se_convert_cs25_o2 PROPERTIES
  LABELS "mbtempest;mbtempest_se_prep"
  TIMEOUT 60
  DEPENDS mbtempest_se_gen_cs25)
_mbt_link_deps(mbtempest_se_convert_cs25_o2 mbtempest_se_gen_cs25)

# ==============================================================================
# Category 2: FV-FV Remapping (serial + parallel)
#   Analytical function: SH (slow harmonic) for order 1
# ==============================================================================

# --- CS → RLL ---
add_mbtempest_test(NAME mbtempest_remap_ne30_rll90_fv_fv_o1
  ARGS -t 5 -l ne30.h5m -l rll90.h5m -w --checkmap -m fv -m fv -o 1 -o 1 --verify --var SH
       -f map_ne30_rll90_fv_fv_o1.nc
  LABELS "mbtempest_remap"
  DEPENDS "")

add_baseline_test(NAME mbtempest_gold_ne30_rll90_fv_fv_o1
  OUTPUT map_ne30_rll90_fv_fv_o1.nc
  BASELINE gold_ne30_rll90_fv_fv_o1.nc
  LABELS "mbtempest_remap"
  DEPENDS mbtempest_remap_ne30_rll90_fv_fv_o1)

# Partition meshes for 2-rank parallel tests
add_partition_test(NAME mbtempest_partition_ne30_rll90_np2
  NPROCS 2
  TARGET rll90.h5m SOURCE ne30.h5m
  OUTPUT_TARGET rll90_part2_ne30_rll90.h5m
  LABELS "mbtempest_remap"
  OUTPUT_INFERRED ne30_inferred2_ne30_rll90.h5m)
add_partition_test(NAME mbtempest_partition_ne30_rll90_np4
  NPROCS 4
  TARGET rll90.h5m SOURCE ne30.h5m
  OUTPUT_TARGET rll90_part4_ne30_rll90.h5m
  LABELS "mbtempest_remap"
  OUTPUT_INFERRED ne30_inferred4_ne30_rll90.h5m)

# Parallel: 2 ranks (uses partitioned meshes: ne30_inferred_ne30_rll90.h5m and rll90_part_ne30_rll90.h5m)
add_mbtempest_mpi_test(NAME mbtempest_remap_ne30_rll90_fv_fv_o1_np2
  NPROCS 2
  ARGS -t 5 -l ne30_inferred2_ne30_rll90.h5m -l rll90_part2_ne30_rll90.h5m -w --checkmap -m fv -m fv -o 1 -o 1 --verify --var SH
       -f map_ne30_rll90_fv_fv_o1_np2.nc
  LABELS "mbtempest_remap"
  DEPENDS "mbtempest_partition_ne30_rll90_np2")

# Serial vs parallel consistency
add_map_compare_test(CHECK_FIELDS
  NAME mbtempest_compare_ne30_rll90_fv_fv_o1_serial_vs_np2
  MAP1 ${MBTEMPEST_TEST_DIR}/map_ne30_rll90_fv_fv_o1.nc
  MAP2 ${MBTEMPEST_TEST_DIR}/map_ne30_rll90_fv_fv_o1_np2.nc
  TOL 0.0
  LABELS "mbtempest_parallel"
  DEPENDS "mbtempest_remap_ne30_rll90_fv_fv_o1;mbtempest_remap_ne30_rll90_fv_fv_o1_np2")

# Partition meshes for 4-rank parallel tests

# Parallel: 4 ranks
add_mbtempest_mpi_test(NAME mbtempest_remap_ne30_rll90_fv_fv_o1_np4
  NPROCS 4
  ARGS -t 5 -l ne30_inferred4_ne30_rll90.h5m -l rll90_part4_ne30_rll90.h5m -w --checkmap -m fv -m fv -o 1 -o 1 --verify --var SH
       -f map_ne30_rll90_fv_fv_o1_np4.nc
  LABELS "mbtempest_remap"
  DEPENDS "mbtempest_partition_ne30_rll90_np4")

add_map_compare_test(CHECK_FIELDS
  NAME mbtempest_compare_ne30_rll90_fv_fv_o1_serial_vs_np4
  MAP1 ${MBTEMPEST_TEST_DIR}/map_ne30_rll90_fv_fv_o1.nc
  MAP2 ${MBTEMPEST_TEST_DIR}/map_ne30_rll90_fv_fv_o1_np4.nc
  TOL 0.0
  LABELS "mbtempest_parallel"
  DEPENDS "mbtempest_remap_ne30_rll90_fv_fv_o1;mbtempest_remap_ne30_rll90_fv_fv_o1_np4")

# --- CS → ICO ---
add_mbtempest_test(NAME mbtempest_remap_ne30_ico30_fv_fv_o1
  ARGS -t 5 -l ne30.h5m -l ico30.h5m -w --checkmap -m fv -m fv -o 1 -o 1 --verify --var SH
       -f map_ne30_ico30_fv_fv_o1.nc
  LABELS "mbtempest_remap"
  DEPENDS "")

add_baseline_test(NAME mbtempest_gold_ne30_ico30_fv_fv_o1
  OUTPUT map_ne30_ico30_fv_fv_o1.nc
  BASELINE gold_ne30_ico30_fv_fv_o1.nc
  LABELS "mbtempest_remap"
  DEPENDS mbtempest_remap_ne30_ico30_fv_fv_o1)

add_partition_test(NAME mbtempest_partition_ne30_ico30_np2
  NPROCS 2
  TARGET ico30.h5m SOURCE ne30.h5m
  OUTPUT_TARGET ico30_part2_ne30_ico30.h5m
  LABELS "mbtempest_remap"
  OUTPUT_INFERRED ne30_inferred2_ne30_ico30.h5m)

add_mbtempest_mpi_test(NAME mbtempest_remap_ne30_ico30_fv_fv_o1_np2
  NPROCS 2
  ARGS -t 5 -l ne30_inferred2_ne30_ico30.h5m -l ico30_part2_ne30_ico30.h5m -w --checkmap -m fv -m fv -o 1 -o 1 --verify --var SH
       -f map_ne30_ico30_fv_fv_o1_np2.nc
  LABELS "mbtempest_remap"
  DEPENDS "mbtempest_partition_ne30_ico30_np2")

add_map_compare_test(CHECK_FIELDS
  NAME mbtempest_compare_ne30_ico30_fv_fv_o1_serial_vs_np2
  MAP1 ${MBTEMPEST_TEST_DIR}/map_ne30_ico30_fv_fv_o1.nc
  MAP2 ${MBTEMPEST_TEST_DIR}/map_ne30_ico30_fv_fv_o1_np2.nc
  TOL 0.0
  LABELS "mbtempest_parallel"
  DEPENDS "mbtempest_remap_ne30_ico30_fv_fv_o1;mbtempest_remap_ne30_ico30_fv_fv_o1_np2")

# --- CS → ICOD (dual) ---
add_mbtempest_test(NAME mbtempest_remap_ne30_icod30_fv_fv_o1
  ARGS -t 5 -l ne30.h5m -l icod30.h5m -w --checkmap -m fv -m fv -o 1 -o 1 --verify --var SH
       -f map_ne30_icod30_fv_fv_o1.nc
  LABELS "mbtempest_remap"
  DEPENDS "")

add_baseline_test(NAME mbtempest_gold_ne30_icod30_fv_fv_o1
  OUTPUT map_ne30_icod30_fv_fv_o1.nc
  BASELINE gold_ne30_icod30_fv_fv_o1.nc
  LABELS "mbtempest_remap"
  DEPENDS mbtempest_remap_ne30_icod30_fv_fv_o1)

add_partition_test(NAME mbtempest_partition_ne30_icod30_np2
  NPROCS 2
  TARGET icod30.h5m SOURCE ne30.h5m
  OUTPUT_TARGET icod30_part2_ne30_icod30.h5m
  LABELS "mbtempest_remap"
  OUTPUT_INFERRED ne30_inferred2_ne30_icod30.h5m)
add_partition_test(NAME mbtempest_partition_ne30_icod30_np4
  NPROCS 4
  TARGET icod30.h5m SOURCE ne30.h5m
  OUTPUT_TARGET icod30_part4_ne30_icod30.h5m
  LABELS "mbtempest_remap"
  OUTPUT_INFERRED ne30_inferred4_ne30_icod30.h5m)

add_mbtempest_mpi_test(NAME mbtempest_remap_ne30_icod30_fv_fv_o1_np2
  NPROCS 2
  ARGS -t 5 -l ne30_inferred2_ne30_icod30.h5m -l icod30_part2_ne30_icod30.h5m -w --checkmap -m fv -m fv -o 1 -o 1 --verify --var SH
       -f map_ne30_icod30_fv_fv_o1_np2.nc
  LABELS "mbtempest_remap"
  DEPENDS "mbtempest_partition_ne30_icod30_np2")

add_map_compare_test(CHECK_FIELDS
  NAME mbtempest_compare_ne30_icod30_fv_fv_o1_serial_vs_np2
  MAP1 ${MBTEMPEST_TEST_DIR}/map_ne30_icod30_fv_fv_o1.nc
  MAP2 ${MBTEMPEST_TEST_DIR}/map_ne30_icod30_fv_fv_o1_np2.nc
  TOL 0.0
  LABELS "mbtempest_parallel"
  DEPENDS "mbtempest_remap_ne30_icod30_fv_fv_o1;mbtempest_remap_ne30_icod30_fv_fv_o1_np2")

# --- RLL → CS ---
add_mbtempest_test(NAME mbtempest_remap_rll90_ne30_fv_fv_o1
  ARGS -t 5 -l rll90.h5m -l ne30.h5m -w --checkmap -m fv -m fv -o 1 -o 1 --verify --var SH
       -f map_rll90_ne30_fv_fv_o1.nc
  LABELS "mbtempest_remap"
  DEPENDS "")

add_baseline_test(NAME mbtempest_gold_rll90_ne30_fv_fv_o1
  OUTPUT map_rll90_ne30_fv_fv_o1.nc
  BASELINE gold_rll90_ne30_fv_fv_o1.nc
  LABELS "mbtempest_remap"
  DEPENDS mbtempest_remap_rll90_ne30_fv_fv_o1)

add_partition_test(NAME mbtempest_partition_rll90_ne30_np2
  NPROCS 2
  TARGET ne30.h5m SOURCE rll90.h5m
  OUTPUT_TARGET ne30_part2_rll90_ne30.h5m
  LABELS "mbtempest_remap"
  OUTPUT_INFERRED rll90_inferred2_rll90_ne30.h5m)

# mbpart --scale_sphere must leave both meshes bit-identical to the inputs, or a map computed
# from the partitioned files no longer equals the one computed from the originals.
add_partition_test(NAME mbtempest_partition_rll90_ne30_np2_scaled
  NPROCS 2
  TARGET ne30.h5m SOURCE rll90.h5m
  OUTPUT_TARGET ne30_part2s_rll90_ne30.h5m
  SCALE_SPHERE
  LABELS "mbtempest_remap"
  OUTPUT_INFERRED rll90_inferred2s_rll90_ne30.h5m)

# mbcmpmaps compares cell centres and corners as points on the sphere: the same cells written
# from a SCRIP file and from a mesh (pole listed twice vs once, 0..360 vs -180..180, another
# start corner, another nv) must compare as exactly equal, and a corner moved by 1e-9 deg must not.
find_program(MBTEMPEST_NCGEN ncgen HINTS ${NETCDF_DIR}/bin DOC "NetCDF's ncgen, to build small map files from CDL")
if(MBTEMPEST_NCGEN)
  set(_cc ${CMAKE_CURRENT_SOURCE_DIR}/cmpmaps_coords)
  foreach(_case "same_cells;mesh_like;0" "moved_corner;moved_corner;1")
    list(GET _case 0 _name)
    list(GET _case 1 _cdl)
    list(GET _case 2 _expect)
    add_test(NAME mbtempest_cmpmaps_coords_${_name}
      COMMAND ${CMAKE_COMMAND} -DNCGEN=${MBTEMPEST_NCGEN} -DMBCMPMAPS=${MBCMPMAPS_EXE}
              -DCDL1=${_cc}/scrip_like.cdl -DCDL2=${_cc}/${_cdl}.cdl -DEXPECT=${_expect}
              -DWORKDIR=${MBTEMPEST_TEST_DIR} -DPREFIX=cmpmaps_${_name}
              -P ${_cc}/run_cmpmaps_coords.cmake)
    set_tests_properties(mbtempest_cmpmaps_coords_${_name} PROPERTIES
      LABELS "mbtempest;mbtempest_verify" TIMEOUT 60)
  endforeach()
endif()

add_mbtempest_mpi_test(NAME mbtempest_remap_rll90_ne30_fv_fv_o1_np2
  NPROCS 2
  ARGS -t 5 -l rll90_inferred2_rll90_ne30.h5m -l ne30_part2_rll90_ne30.h5m -w --checkmap -m fv -m fv -o 1 -o 1 --verify --var SH
       -f map_rll90_ne30_fv_fv_o1_np2.nc
  LABELS "mbtempest_remap"
  DEPENDS "mbtempest_partition_rll90_ne30_np2")

add_map_compare_test(CHECK_FIELDS
  NAME mbtempest_compare_rll90_ne30_fv_fv_o1_serial_vs_np2
  MAP1 ${MBTEMPEST_TEST_DIR}/map_rll90_ne30_fv_fv_o1.nc
  MAP2 ${MBTEMPEST_TEST_DIR}/map_rll90_ne30_fv_fv_o1_np2.nc
  TOL 0.0
  LABELS "mbtempest_parallel"
  DEPENDS "mbtempest_remap_rll90_ne30_fv_fv_o1;mbtempest_remap_rll90_ne30_fv_fv_o1_np2")

# --- ICO → CS ---
add_mbtempest_test(NAME mbtempest_remap_ico30_ne30_fv_fv_o1
  ARGS -t 5 -l ico30.h5m -l ne30.h5m -w --checkmap -m fv -m fv -o 1 -o 1 --verify --var SH
       -f map_ico30_ne30_fv_fv_o1.nc
  LABELS "mbtempest_remap"
  DEPENDS "")

add_baseline_test(NAME mbtempest_gold_ico30_ne30_fv_fv_o1
  OUTPUT map_ico30_ne30_fv_fv_o1.nc
  BASELINE gold_ico30_ne30_fv_fv_o1.nc
  LABELS "mbtempest_remap"
  DEPENDS mbtempest_remap_ico30_ne30_fv_fv_o1)

add_partition_test(NAME mbtempest_partition_ico30_ne30_np2
  NPROCS 2
  TARGET ne30.h5m SOURCE ico30.h5m
  OUTPUT_TARGET ne30_part2_ico30_ne30.h5m
  LABELS "mbtempest_remap"
  OUTPUT_INFERRED ico30_inferred2_ico30_ne30.h5m)

add_mbtempest_mpi_test(NAME mbtempest_remap_ico30_ne30_fv_fv_o1_np2
  NPROCS 2
  ARGS -t 5 -l ico30_inferred2_ico30_ne30.h5m -l ne30_part2_ico30_ne30.h5m -w --checkmap -m fv -m fv -o 1 -o 1 --verify --var SH
       -f map_ico30_ne30_fv_fv_o1_np2.nc
  LABELS "mbtempest_remap"
  DEPENDS "mbtempest_partition_ico30_ne30_np2")

add_map_compare_test(CHECK_FIELDS
  NAME mbtempest_compare_ico30_ne30_fv_fv_o1_serial_vs_np2
  MAP1 ${MBTEMPEST_TEST_DIR}/map_ico30_ne30_fv_fv_o1.nc
  MAP2 ${MBTEMPEST_TEST_DIR}/map_ico30_ne30_fv_fv_o1_np2.nc
  TOL 0.0
  LABELS "mbtempest_parallel"
  DEPENDS "mbtempest_remap_ico30_ne30_fv_fv_o1;mbtempest_remap_ico30_ne30_fv_fv_o1_np2")

# --- Higher order FV-FV (CS10 → RLL10) ---
add_mbtempest_test(NAME mbtempest_remap_ne30_icod30_fv_fv_o2
  ARGS -t 5 -l ne30.h5m -l icod30.h5m -w --checkmap -m fv -m fv -o 2 -o 2 --verify --var SH
       -f map_ne30_icod30_fv_fv_o2.nc
  LABELS "mbtempest_remap"
  DEPENDS "")

add_baseline_test(NAME mbtempest_gold_ne30_icod30_fv_fv_o2
  OUTPUT map_ne30_icod30_fv_fv_o2.nc
  BASELINE gold_ne30_icod30_fv_fv_o2.nc
  LABELS "mbtempest_remap"
  DEPENDS mbtempest_remap_ne30_icod30_fv_fv_o2)

add_mbtempest_mpi_test(NAME mbtempest_remap_ne30_icod30_fv_fv_o2_np2
  NPROCS 2
  ARGS -t 5 -l ne30_inferred2_ne30_icod30.h5m -l icod30_part2_ne30_icod30.h5m -w --checkmap -m fv -m fv -o 2 -o 2 --verify --var SH
       -f map_ne30_icod30_fv_fv_o2_np2.nc
  LABELS "mbtempest_remap"
  DEPENDS "mbtempest_partition_ne30_icod30_np2")

add_map_compare_test(CHECK_FIELDS
  NAME mbtempest_compare_ne30_icod30_fv_fv_o2_serial_vs_np2
  MAP1 ${MBTEMPEST_TEST_DIR}/map_ne30_icod30_fv_fv_o2.nc
  MAP2 ${MBTEMPEST_TEST_DIR}/map_ne30_icod30_fv_fv_o2_np2.nc
  TOL 0.0
  LABELS "mbtempest_parallel"
  DEPENDS "mbtempest_remap_ne30_icod30_fv_fv_o2;mbtempest_remap_ne30_icod30_fv_fv_o2_np2")

add_mbtempest_test(NAME mbtempest_remap_ne30_icod30_fv_fv_o3
  ARGS -t 5 -l ne30.h5m -l icod30.h5m -w --checkmap -m fv -m fv -o 3 -o 3 --verify --var SH
       -f map_ne30_icod30_fv_fv_o3.nc
  LABELS "mbtempest_remap"
  DEPENDS "")

add_baseline_test(NAME mbtempest_gold_ne30_icod30_fv_fv_o3
  OUTPUT map_ne30_icod30_fv_fv_o3.nc
  BASELINE gold_ne30_icod30_fv_fv_o3.nc
  LABELS "mbtempest_remap"
  DEPENDS mbtempest_remap_ne30_icod30_fv_fv_o3)

# --- High-order FV-FV in parallel -------------------------------------------------------
# Order >= 2 reconstructs over an adjacency stencil, so the weights of a cell near a partition
# boundary depend on cells owned elsewhere; these are the cases where a decomposition-dependent
# stencil or accumulation order would show up. Order 1 alone does not exercise that.


add_mbtempest_mpi_test(NAME mbtempest_remap_ne30_icod30_fv_fv_o2_np4
  NPROCS 4
  ARGS -t 5 -l ne30_inferred4_ne30_icod30.h5m -l icod30_part4_ne30_icod30.h5m -w --checkmap -m fv -m fv -o 2 -o 2 --verify --var SH
       -f map_ne30_icod30_fv_fv_o2_np4.nc
  LABELS "mbtempest_remap"
  DEPENDS "mbtempest_partition_ne30_icod30_np4")

add_map_compare_test(CHECK_FIELDS
  NAME mbtempest_compare_ne30_icod30_fv_fv_o2_serial_vs_np4
  MAP1 ${MBTEMPEST_TEST_DIR}/map_ne30_icod30_fv_fv_o2.nc
  MAP2 ${MBTEMPEST_TEST_DIR}/map_ne30_icod30_fv_fv_o2_np4.nc
  TOL 0.0
  LABELS "mbtempest_parallel"
  DEPENDS "mbtempest_remap_ne30_icod30_fv_fv_o2;mbtempest_remap_ne30_icod30_fv_fv_o2_np4")

add_mbtempest_mpi_test(NAME mbtempest_remap_ne30_icod30_fv_fv_o3_np2
  NPROCS 2
  ARGS -t 5 -l ne30_inferred2_ne30_icod30.h5m -l icod30_part2_ne30_icod30.h5m -w --checkmap -m fv -m fv -o 3 -o 3 --verify --var SH
       -f map_ne30_icod30_fv_fv_o3_np2.nc
  LABELS "mbtempest_remap"
  DEPENDS "mbtempest_partition_ne30_icod30_np2")

add_map_compare_test(CHECK_FIELDS
  NAME mbtempest_compare_ne30_icod30_fv_fv_o3_serial_vs_np2
  MAP1 ${MBTEMPEST_TEST_DIR}/map_ne30_icod30_fv_fv_o3.nc
  MAP2 ${MBTEMPEST_TEST_DIR}/map_ne30_icod30_fv_fv_o3_np2.nc
  TOL 0.0
  LABELS "mbtempest_parallel"
  DEPENDS "mbtempest_remap_ne30_icod30_fv_fv_o3;mbtempest_remap_ne30_icod30_fv_fv_o3_np2")

add_mbtempest_mpi_test(NAME mbtempest_remap_ne30_icod30_fv_fv_o3_np4
  NPROCS 4
  ARGS -t 5 -l ne30_inferred4_ne30_icod30.h5m -l icod30_part4_ne30_icod30.h5m -w --checkmap -m fv -m fv -o 3 -o 3 --verify --var SH
       -f map_ne30_icod30_fv_fv_o3_np4.nc
  LABELS "mbtempest_remap"
  DEPENDS "mbtempest_partition_ne30_icod30_np4")

add_map_compare_test(CHECK_FIELDS
  NAME mbtempest_compare_ne30_icod30_fv_fv_o3_serial_vs_np4
  MAP1 ${MBTEMPEST_TEST_DIR}/map_ne30_icod30_fv_fv_o3.nc
  MAP2 ${MBTEMPEST_TEST_DIR}/map_ne30_icod30_fv_fv_o3_np4.nc
  TOL 0.0
  LABELS "mbtempest_parallel"
  DEPENDS "mbtempest_remap_ne30_icod30_fv_fv_o3;mbtempest_remap_ne30_icod30_fv_fv_o3_np4")

# Order 4: no serial case existed either, so add the serial run, its gold and both rank counts.
add_mbtempest_test(NAME mbtempest_remap_ne30_icod30_fv_fv_o4
  ARGS -t 5 -l ne30.h5m -l icod30.h5m -w --checkmap -m fv -m fv -o 4 -o 4 --verify --var SH
       -f map_ne30_icod30_fv_fv_o4.nc
  LABELS "mbtempest_remap"
  DEPENDS "")

add_baseline_test(NAME mbtempest_gold_ne30_icod30_fv_fv_o4
  OUTPUT map_ne30_icod30_fv_fv_o4.nc
  BASELINE gold_ne30_icod30_fv_fv_o4.nc
  LABELS "mbtempest_remap"
  DEPENDS mbtempest_remap_ne30_icod30_fv_fv_o4)

add_mbtempest_mpi_test(NAME mbtempest_remap_ne30_icod30_fv_fv_o4_np2
  NPROCS 2
  ARGS -t 5 -l ne30_inferred2_ne30_icod30.h5m -l icod30_part2_ne30_icod30.h5m -w --checkmap -m fv -m fv -o 4 -o 4 --verify --var SH
       -f map_ne30_icod30_fv_fv_o4_np2.nc
  LABELS "mbtempest_remap"
  DEPENDS "mbtempest_partition_ne30_icod30_np2")

add_map_compare_test(CHECK_FIELDS
  NAME mbtempest_compare_ne30_icod30_fv_fv_o4_serial_vs_np2
  MAP1 ${MBTEMPEST_TEST_DIR}/map_ne30_icod30_fv_fv_o4.nc
  MAP2 ${MBTEMPEST_TEST_DIR}/map_ne30_icod30_fv_fv_o4_np2.nc
  TOL 0.0
  LABELS "mbtempest_parallel"
  DEPENDS "mbtempest_remap_ne30_icod30_fv_fv_o4;mbtempest_remap_ne30_icod30_fv_fv_o4_np2")

add_mbtempest_mpi_test(NAME mbtempest_remap_ne30_icod30_fv_fv_o4_np4
  NPROCS 4
  ARGS -t 5 -l ne30_inferred4_ne30_icod30.h5m -l icod30_part4_ne30_icod30.h5m -w --checkmap -m fv -m fv -o 4 -o 4 --verify --var SH
       -f map_ne30_icod30_fv_fv_o4_np4.nc
  LABELS "mbtempest_remap"
  DEPENDS "mbtempest_partition_ne30_icod30_np4")

add_map_compare_test(CHECK_FIELDS
  NAME mbtempest_compare_ne30_icod30_fv_fv_o4_serial_vs_np4
  MAP1 ${MBTEMPEST_TEST_DIR}/map_ne30_icod30_fv_fv_o4.nc
  MAP2 ${MBTEMPEST_TEST_DIR}/map_ne30_icod30_fv_fv_o4_np4.nc
  TOL 0.0
  LABELS "mbtempest_parallel"
  DEPENDS "mbtempest_remap_ne30_icod30_fv_fv_o4;mbtempest_remap_ne30_icod30_fv_fv_o4_np4")

# --- Masked high-order FV-FV ----------------------------------------------------------
# A land mask (GRID_IMASK == 0 on two overlapping caps, with a lake) on the ne30 source.
# Coastal cells must build their order 2 and 3 stencils from wet cells only, and those stencils
# must not depend on the decomposition: every stencil a rank builds is the serial one, entry
# for entry (MBTEMPEST_DUMP_STENCIL), the maps agree bit for bit, and so do the applied
# fields (MBTEMPEST_DUMP_APPLY). The checks need masked_stencil_tool and the dump variables,
# which the manifest replayer has neither of, so this block runs under CTest only.
set(MBT_RECORD_SUSPENDED TRUE)

add_test(NAME mbtempest_mask_ne30
  COMMAND ${MASKED_STENCIL_TOOL_EXE} mask ne30.h5m ne30m.h5m
  WORKING_DIRECTORY ${MBTEMPEST_TEST_DIR})
set_tests_properties(mbtempest_mask_ne30 PROPERTIES LABELS "mbtempest;mbtempest_remap" TIMEOUT 120)
_mbt_require_meshes(mbtempest_mask_ne30)
_mbt_claim_output(mbtempest_mask_ne30 ne30m.h5m)

foreach(_np 2 4)
  add_partition_test(NAME mbtempest_partition_ne30m_icod30_np${_np}
    NPROCS ${_np}
    TARGET icod30.h5m SOURCE ne30m.h5m
    OUTPUT_TARGET icod30_part${_np}_ne30m_icod30.h5m
    LABELS "mbtempest_remap"
    OUTPUT_INFERRED ne30m_inferred${_np}_ne30m_icod30.h5m
    DEPENDS mbtempest_mask_ne30)
endforeach()

foreach(_o 2 3)
  set(_case ne30m_icod30_fv_fv_o${_o})
  add_mbtempest_test(NAME mbtempest_remap_${_case}
    ARGS -t 5 -l ne30m.h5m -l icod30.h5m -w --checkmap -m fv -m fv -o ${_o} -o ${_o} --verify --var SH
         -f map_${_case}.nc
    LABELS "mbtempest_remap"
    DEPENDS mbtempest_mask_ne30)
  set_tests_properties(mbtempest_remap_${_case} PROPERTIES
    ENVIRONMENT "MBTEMPEST_DUMP_STENCIL=stencil_${_case};MBTEMPEST_DUMP_APPLY=apply_${_case}")

  # no stencil holds or belongs to a land cell
  add_test(NAME mbtempest_stencil_${_case}
    COMMAND ${MASKED_STENCIL_TOOL_EXE} stencil ne30m.h5m stencil_${_case}.0
    WORKING_DIRECTORY ${MBTEMPEST_TEST_DIR})
  set_tests_properties(mbtempest_stencil_${_case} PROPERTIES
    LABELS "mbtempest;mbtempest_verify" TIMEOUT 120 DEPENDS mbtempest_remap_${_case})
  _mbt_link_deps(mbtempest_stencil_${_case} "mbtempest_remap_${_case};mbtempest_mask_ne30")

  foreach(_np 2 4)
    add_mbtempest_mpi_test(NAME mbtempest_remap_${_case}_np${_np}
      NPROCS ${_np}
      ARGS -t 5 -l ne30m_inferred${_np}_ne30m_icod30.h5m -l icod30_part${_np}_ne30m_icod30.h5m -w --checkmap
           -m fv -m fv -o ${_o} -o ${_o} --verify --var SH -f map_${_case}_np${_np}.nc
      LABELS "mbtempest_remap"
      DEPENDS "mbtempest_partition_ne30m_icod30_np${_np}")
    if(TEST mbtempest_remap_${_case}_np${_np})
      set_tests_properties(mbtempest_remap_${_case}_np${_np} PROPERTIES
        ENVIRONMENT "MBTEMPEST_DUMP_STENCIL=stencil_${_case}_np${_np};MBTEMPEST_DUMP_APPLY=apply_${_case}_np${_np}")
      math(EXPR _last "${_np} - 1")
      set(_stencils "")
      set(_applies "")
      foreach(_r RANGE ${_last})
        list(APPEND _stencils stencil_${_case}_np${_np}.${_r})
        list(APPEND _applies apply_${_case}_np${_np}.0.${_r})
      endforeach()
      set(_deps "mbtempest_remap_${_case};mbtempest_remap_${_case}_np${_np}")
      add_test(NAME mbtempest_stencil_${_case}_serial_vs_np${_np}
        COMMAND ${MASKED_STENCIL_TOOL_EXE} stencil ne30m.h5m stencil_${_case}.0 ${_stencils}
        WORKING_DIRECTORY ${MBTEMPEST_TEST_DIR})
      add_test(NAME mbtempest_apply_${_case}_serial_vs_np${_np}
        COMMAND ${MASKED_STENCIL_TOOL_EXE} apply apply_${_case}.0.0 ${_applies}
        WORKING_DIRECTORY ${MBTEMPEST_TEST_DIR})
      foreach(_t mbtempest_stencil_${_case}_serial_vs_np${_np} mbtempest_apply_${_case}_serial_vs_np${_np})
        set_tests_properties(${_t} PROPERTIES
          LABELS "mbtempest;mbtempest_parallel;mbtempest_verify" TIMEOUT 120 DEPENDS "${_deps}")
        _mbt_link_deps(${_t} "${_deps}")
      endforeach()
    endif()
    add_map_compare_test(CHECK_FIELDS
      NAME mbtempest_compare_${_case}_serial_vs_np${_np}
      MAP1 ${MBTEMPEST_TEST_DIR}/map_${_case}.nc
      MAP2 ${MBTEMPEST_TEST_DIR}/map_${_case}_np${_np}.nc
      TOL 0.0
      LABELS "mbtempest_parallel"
      DEPENDS "mbtempest_remap_${_case};mbtempest_remap_${_case}_np${_np}")
  endforeach()
endforeach()
unset(MBT_RECORD_SUSPENDED)

# ==============================================================================
# Category 3: CGLL-FV Remapping (serial only for now)
#   Uses SE-tagged CS meshes (ne30_se_o*.h5m) with GLOBAL_DOFS tag
#   High-order uses SV (stationary vortex) for analytical test
#
#   Note: DGLL tests are currently disabled. DGLL requires per-element DOF
#   numbering which mbconvert -B does not yet generate. Only CGLL is supported.
# ==============================================================================

# CGLL → FV, order 2-1
add_mbtempest_test(NAME mbtempest_remap_cgll_fv_o2_o1
  ARGS -t 5 -l ne30_se_o2.h5m -l rll90.h5m -w -m cgll -m fv -o 2 -o 1
       -g GLOBAL_DOFS -g GLOBAL_ID --verify --var SV
       -f map_cgll_fv_o2_o1.nc
  LABELS "mbtempest_remap;mbtempest_se"
  DEPENDS "mbtempest_se_convert_cs30_o2")

add_baseline_test(NAME mbtempest_gold_cgll_fv_o2_o1
  OUTPUT map_cgll_fv_o2_o1.nc
  BASELINE gold_cgll_fv_o2_o1.nc
  LABELS "mbtempest_remap;mbtempest_se"
  DEPENDS mbtempest_remap_cgll_fv_o2_o1)

# CGLL → FV, order 4-1 (high-order, vortex field)
add_mbtempest_test(NAME mbtempest_remap_cgll_fv_o4_o1
  ARGS -t 5 -l ne30_se_o4.h5m -l rll90.h5m -w -m cgll -m fv -o 4 -o 1
       -g GLOBAL_DOFS -g GLOBAL_ID --verify --var SV
       -f map_cgll_fv_o4_o1.nc
  LABELS "mbtempest_remap;mbtempest_se"
  DEPENDS "mbtempest_se_convert_cs30_o4")

add_baseline_test(NAME mbtempest_gold_cgll_fv_o4_o1
  OUTPUT map_cgll_fv_o4_o1.nc
  BASELINE gold_cgll_fv_o4_o1.nc
  LABELS "mbtempest_remap;mbtempest_se"
  DEPENDS mbtempest_remap_cgll_fv_o4_o1)

# CGLL → FV, order 4-1 with monotonicity
add_mbtempest_test(NAME mbtempest_remap_cgll_fv_o4_o1_mono1
  ARGS -t 5 -l ne30_se_o4.h5m -l rll90.h5m -w -m cgll -m fv -o 4 -o 1
       -g GLOBAL_DOFS -g GLOBAL_ID --monotonicity 1 --verify --var SV
       -f map_cgll_fv_o4_o1_mono1.nc
  LABELS "mbtempest_remap;mbtempest_se;mbtempest_options"
  DEPENDS "mbtempest_se_convert_cs30_o4")

add_baseline_test(NAME mbtempest_gold_cgll_fv_o4_o1_mono1
  OUTPUT map_cgll_fv_o4_o1_mono1.nc
  BASELINE gold_cgll_fv_o4_o1_mono1.nc
  LABELS "mbtempest_remap;mbtempest_se;mbtempest_options"
  DEPENDS mbtempest_remap_cgll_fv_o4_o1_mono1)

# --- Parallel CGLL-FV tests ---
# Partition SE source mesh and FV target mesh for 2-rank runs
add_partition_test(NAME mbtempest_partition_se_cgll_fv_np2
  NPROCS 2
  TARGET rll90.h5m SOURCE ne30_se_o4.h5m
  OUTPUT_TARGET rll90_part2_se_cgll_fv.h5m
  LABELS "mbtempest_se"
  OUTPUT_INFERRED ne30_se_o4_inferred2_se_cgll_fv.h5m)

# CGLL→FV order 4, parallel (2 ranks)
add_mbtempest_mpi_test(NAME mbtempest_remap_cgll_fv_o4_o1_np2
  NPROCS 2
  ARGS -t 5 -l ne30_se_o4_inferred2_se_cgll_fv.h5m -l rll90_part2_se_cgll_fv.h5m -w -m cgll -m fv -o 4 -o 1
       -g GLOBAL_DOFS -g GLOBAL_ID --verify --var SV
       -f map_cgll_fv_o4_o1_np2.nc
  LABELS "mbtempest_remap;mbtempest_se"
  DEPENDS "mbtempest_se_convert_cs30_o4;mbtempest_partition_se_cgll_fv_np2")

# Serial vs parallel consistency for CGLL→FV
add_map_compare_test(CHECK_FIELDS
  NAME mbtempest_compare_cgll_fv_o4_o1_serial_vs_np2
  MAP1 ${MBTEMPEST_TEST_DIR}/map_cgll_fv_o4_o1.nc
  MAP2 ${MBTEMPEST_TEST_DIR}/map_cgll_fv_o4_o1_np2.nc
  TOL 0.0
  LABELS "mbtempest_parallel;mbtempest_se"
  DEPENDS "mbtempest_remap_cgll_fv_o4_o1;mbtempest_remap_cgll_fv_o4_o1_np2")

# Partition SE order 2 source mesh
add_partition_test(NAME mbtempest_partition_se_cgll_o2_fv_np2
  NPROCS 2
  TARGET rll90.h5m SOURCE ne30_se_o2.h5m
  OUTPUT_TARGET rll90_part2_se_cgll_o2_fv.h5m
  LABELS "mbtempest_se"
  OUTPUT_INFERRED ne30_se_o2_inferred2_se_cgll_o2_fv.h5m)

# CGLL→FV order 2, parallel (2 ranks)
add_mbtempest_mpi_test(NAME mbtempest_remap_cgll_fv_o2_o1_np2
  NPROCS 2
  ARGS -t 5 -l ne30_se_o2_inferred2_se_cgll_o2_fv.h5m -l rll90_part2_se_cgll_o2_fv.h5m -w -m cgll -m fv -o 2 -o 1
       -g GLOBAL_DOFS -g GLOBAL_ID --verify --var SV
       -f map_cgll_fv_o2_o1_np2.nc
  LABELS "mbtempest_remap;mbtempest_se"
  DEPENDS "mbtempest_se_convert_cs30_o2;mbtempest_partition_se_cgll_o2_fv_np2")

add_map_compare_test(CHECK_FIELDS
  NAME mbtempest_compare_cgll_fv_o2_o1_serial_vs_np2
  MAP1 ${MBTEMPEST_TEST_DIR}/map_cgll_fv_o2_o1.nc
  MAP2 ${MBTEMPEST_TEST_DIR}/map_cgll_fv_o2_o1_np2.nc
  TOL 0.0
  LABELS "mbtempest_parallel;mbtempest_se"
  DEPENDS "mbtempest_remap_cgll_fv_o2_o1;mbtempest_remap_cgll_fv_o2_o1_np2")

# ==============================================================================
# Category 4: FV-CGLL Remapping (serial only)
#   Target is a CS mesh with GLOBAL_DOFS tag
# ==============================================================================

# FV → CGLL, order 1-4
add_mbtempest_test(NAME mbtempest_remap_fv_cgll_o1_o4
  ARGS -t 5 -l rll90.h5m -l ne30_se_o4.h5m -w -m fv -m cgll -o 1 -o 4
       -g GLOBAL_ID -g GLOBAL_DOFS --verify --var SV
       -f map_fv_cgll_o1_o4.nc
  LABELS "mbtempest_remap;mbtempest_se"
  DEPENDS "mbtempest_se_convert_cs30_o4")

add_mbtempest_test(NAME mbtempest_remap_fv_cgll_o2_o4
  ARGS -t 5 -l ne30.h5m -l ne30_se_o4.h5m -w -m fv -m cgll -o 2 -o 4
       -g GLOBAL_ID -g GLOBAL_DOFS --verify --var SV
       -f map_fv_cgll_o2_o4.nc
  LABELS "mbtempest_remap;mbtempest_se"
  DEPENDS "mbtempest_se_convert_cs30_o4")

add_baseline_test(NAME mbtempest_gold_fv_cgll_o1_o4
  OUTPUT map_fv_cgll_o1_o4.nc
  BASELINE gold_fv_cgll_o1_o4.nc
  LABELS "mbtempest_remap;mbtempest_se"
  DEPENDS mbtempest_remap_fv_cgll_o1_o4)

# ==============================================================================
# Category 5: CGLL-CGLL Remapping (serial only)
#   Both source and target are CS meshes with GLOBAL_DOFS tag
# ==============================================================================

# CGLL → CGLL, order 4-4 (CS30 → CS25)
add_mbtempest_test(NAME mbtempest_remap_cgll_cgll_o4_o4
  ARGS -t 5 -l ne30_se_o4.h5m -l ne25_se_o4.h5m -w -m cgll -m cgll -o 4 -o 4
       -g GLOBAL_DOFS -g GLOBAL_DOFS --verify --var SV
       -f map_cgll_cgll_o4_o4.nc
  LABELS "mbtempest_remap;mbtempest_se"
  DEPENDS "mbtempest_se_convert_cs30_o4;mbtempest_se_convert_cs25_o4")

add_baseline_test(NAME mbtempest_gold_cgll_cgll_o4_o4
  OUTPUT map_cgll_cgll_o4_o4.nc
  BASELINE gold_cgll_cgll_o4_o4.nc
  LABELS "mbtempest_remap;mbtempest_se"
  DEPENDS mbtempest_remap_cgll_cgll_o4_o4)

# CGLL -> CGLL without conservation. The rows are then normalised by the geometric nodal area,
# which is the sum over every element meeting at the node, so a node on a partition boundary is
# only right if those areas are assembled across the ranks like the rows themselves. The serial
# map here is the reference for the parallel comparisons below; there is no gold file for it.
add_mbtempest_test(NAME mbtempest_remap_cgll_cgll_o4_o4_noconserve
  ARGS -t 5 -l ne30_se_o4.h5m -l ne25_se_o4.h5m -w --checkmap -m cgll -m cgll -o 4 -o 4
       -g GLOBAL_DOFS -g GLOBAL_DOFS --noconserve --verify --var SV
       -f map_cgll_cgll_o4_o4_noconserve.nc
  LABELS "mbtempest_remap;mbtempest_se"
  DEPENDS "mbtempest_se_convert_cs30_o4;mbtempest_se_convert_cs25_o4")

# ==============================================================================
# Category 5b: DGLL Remapping (serial only)
#   Uses DGLOBAL_DOFS tag (discontinuous DOFs) generated by mbconvert -B
#   alongside GLOBAL_DOFS. All SE mesh prep steps produce both tags.
# ==============================================================================

# DGLL → FV, order 4-1
add_mbtempest_test(NAME mbtempest_remap_dgll_fv_o4_o1
  ARGS -t 5 -l ne30_se_o4.h5m -l rll90.h5m -w -m dgll -m fv -o 4 -o 1
       -g DGLOBAL_DOFS -g GLOBAL_ID --verify --var SV
       -f map_dgll_fv_o4_o1.nc
  LABELS "mbtempest_remap;mbtempest_se;mbtempest_dgll"
  DEPENDS "mbtempest_se_convert_cs30_o4")

add_baseline_test(NAME mbtempest_gold_dgll_fv_o4_o1
  OUTPUT map_dgll_fv_o4_o1.nc
  BASELINE gold_dgll_fv_o4_o1.nc
  LABELS "mbtempest_remap;mbtempest_se;mbtempest_dgll"
  DEPENDS mbtempest_remap_dgll_fv_o4_o1)

# FV → DGLL, order 1-4
add_mbtempest_test(NAME mbtempest_remap_fv_dgll_o1_o4
  ARGS -t 5 -l rll90.h5m -l ne30_se_o4.h5m -w -m fv -m dgll -o 1 -o 4
       -g GLOBAL_ID -g DGLOBAL_DOFS --verify --var SV
       -f map_fv_dgll_o1_o4.nc
  LABELS "mbtempest_remap;mbtempest_se;mbtempest_dgll"
  DEPENDS "mbtempest_se_convert_cs30_o4")

add_baseline_test(NAME mbtempest_gold_fv_dgll_o1_o4
  OUTPUT map_fv_dgll_o1_o4.nc
  BASELINE gold_fv_dgll_o1_o4.nc
  LABELS "mbtempest_remap;mbtempest_se;mbtempest_dgll"
  DEPENDS mbtempest_remap_fv_dgll_o1_o4)

# DGLL → DGLL, order 4-4 (CS30 → CS25)
add_mbtempest_test(NAME mbtempest_remap_dgll_dgll_o4_o4
  ARGS -t 5 -l ne30_se_o4.h5m -l ne25_se_o4.h5m -w -m dgll -m dgll -o 4 -o 4
       -g DGLOBAL_DOFS -g DGLOBAL_DOFS --verify --var SV
       -f map_dgll_dgll_o4_o4.nc
  LABELS "mbtempest_remap;mbtempest_se;mbtempest_dgll"
  DEPENDS "mbtempest_se_convert_cs30_o4;mbtempest_se_convert_cs25_o4")

add_baseline_test(NAME mbtempest_gold_dgll_dgll_o4_o4
  OUTPUT map_dgll_dgll_o4_o4.nc
  BASELINE gold_dgll_dgll_o4_o4.nc
  LABELS "mbtempest_remap;mbtempest_se;mbtempest_dgll"
  DEPENDS mbtempest_remap_dgll_dgll_o4_o4)

# DGLL → CGLL, order 4-4 (CS30 → CS25)
add_mbtempest_test(NAME mbtempest_remap_dgll_cgll_o4_o4
  ARGS -t 5 -l ne30_se_o4.h5m -l ne25_se_o4.h5m -w -m dgll -m cgll -o 4 -o 4
       -g DGLOBAL_DOFS -g GLOBAL_DOFS --verify --var SV
       -f map_dgll_cgll_o4_o4.nc
  LABELS "mbtempest_remap;mbtempest_se;mbtempest_dgll"
  DEPENDS "mbtempest_se_convert_cs30_o4;mbtempest_se_convert_cs25_o4")

add_baseline_test(NAME mbtempest_gold_dgll_cgll_o4_o4
  OUTPUT map_dgll_cgll_o4_o4.nc
  BASELINE gold_dgll_cgll_o4_o4.nc
  LABELS "mbtempest_remap;mbtempest_se;mbtempest_dgll"
  DEPENDS mbtempest_remap_dgll_cgll_o4_o4)

# CGLL → DGLL, order 4-4 (CS30 → CS25)
add_mbtempest_test(NAME mbtempest_remap_cgll_dgll_o4_o4
  ARGS -t 5 -l ne30_se_o4.h5m -l ne25_se_o4.h5m -w -m cgll -m dgll -o 4 -o 4
       -g GLOBAL_DOFS -g DGLOBAL_DOFS --verify --var SV
       -f map_cgll_dgll_o4_o4.nc
  LABELS "mbtempest_remap;mbtempest_se;mbtempest_dgll"
  DEPENDS "mbtempest_se_convert_cs30_o4;mbtempest_se_convert_cs25_o4")

add_mbtempest_test(NAME mbtempest_remap_cgll_cgll_o2_o2
  ARGS -t 5 -l ne30_se_o2.h5m -l ne25_se_o2.h5m -w -m cgll -m cgll -o 2 -o 2
       -g GLOBAL_DOFS -g GLOBAL_DOFS --verify --var SV
       -f map_cgll_cgll_o2_o2.nc
  LABELS "mbtempest_remap;mbtempest_se"
  DEPENDS "mbtempest_se_convert_cs30_o2;mbtempest_se_convert_cs25_o2")

add_mbtempest_test(NAME mbtempest_remap_dgll_dgll_o2_o2
  ARGS -t 5 -l ne30_se_o2.h5m -l ne25_se_o2.h5m -w -m dgll -m dgll -o 2 -o 2
       -g DGLOBAL_DOFS -g DGLOBAL_DOFS --verify --var SV
       -f map_dgll_dgll_o2_o2.nc
  LABELS "mbtempest_remap;mbtempest_se;mbtempest_dgll"
  DEPENDS "mbtempest_se_convert_cs30_o2;mbtempest_se_convert_cs25_o2")

add_mbtempest_test(NAME mbtempest_remap_dgll_cgll_o2_o2
  ARGS -t 5 -l ne30_se_o2.h5m -l ne25_se_o2.h5m -w -m dgll -m cgll -o 2 -o 2
       -g DGLOBAL_DOFS -g GLOBAL_DOFS --verify --var SV
       -f map_dgll_cgll_o2_o2.nc
  LABELS "mbtempest_remap;mbtempest_se;mbtempest_dgll"
  DEPENDS "mbtempest_se_convert_cs30_o2;mbtempest_se_convert_cs25_o2")

add_mbtempest_test(NAME mbtempest_remap_cgll_dgll_o2_o2
  ARGS -t 5 -l ne30_se_o2.h5m -l ne25_se_o2.h5m -w -m cgll -m dgll -o 2 -o 2
       -g GLOBAL_DOFS -g DGLOBAL_DOFS --verify --var SV
       -f map_cgll_dgll_o2_o2.nc
  LABELS "mbtempest_remap;mbtempest_se;mbtempest_dgll"
  DEPENDS "mbtempest_se_convert_cs30_o2;mbtempest_se_convert_cs25_o2")

add_baseline_test(NAME mbtempest_gold_cgll_dgll_o4_o4
  OUTPUT map_cgll_dgll_o4_o4.nc
  BASELINE gold_cgll_dgll_o4_o4.nc
  LABELS "mbtempest_remap;mbtempest_se;mbtempest_dgll"
  DEPENDS mbtempest_remap_cgll_dgll_o4_o4)

# ==============================================================================
# Category 6: FV Sub-methods (--fvmethod)
# ==============================================================================

# Bilinear (skips intersection)
add_mbtempest_test(NAME mbtempest_remap_ne30_rll90_fv_fv_bilin
  ARGS -t 5 -l ne30.h5m -l rll90.h5m -w -m fv -m fv -o 1 -o 1 --fvmethod bilin --checkmap --verify --var SH
       --verify --var SH -f map_ne30_rll90_fv_fv_bilin.nc
  LABELS "mbtempest_remap;mbtempest_fvmethod"
  DEPENDS "")

add_baseline_test(NAME mbtempest_gold_ne30_rll90_fv_fv_bilin
  OUTPUT map_ne30_rll90_fv_fv_bilin.nc
  BASELINE gold_ne30_rll90_fv_fv_bilin.nc
  LABELS "mbtempest_remap;mbtempest_fvmethod"
  DEPENDS mbtempest_remap_ne30_rll90_fv_fv_bilin)

# Delaunay (skips intersection)
add_mbtempest_test(NAME mbtempest_remap_ne30_rll90_fv_fv_delaunay
  ARGS -t 5 -l ne30.h5m -l rll90.h5m -w -m fv -m fv -o 1 -o 1 --fvmethod delaunay --checkmap --verify --var SH
       --verify --var SH -f map_ne30_rll90_fv_fv_delaunay.nc
  LABELS "mbtempest_remap;mbtempest_fvmethod"
  DEPENDS "")

add_baseline_test(NAME mbtempest_gold_ne30_rll90_fv_fv_delaunay
  OUTPUT map_ne30_rll90_fv_fv_delaunay.nc
  BASELINE gold_ne30_rll90_fv_fv_delaunay.nc
  LABELS "mbtempest_remap;mbtempest_fvmethod"
  DEPENDS mbtempest_remap_ne30_rll90_fv_fv_delaunay)

# Integrated bilinear
add_mbtempest_test(NAME mbtempest_remap_ne30_rll90_fv_fv_intbilin
  ARGS -t 5 -l ne30.h5m -l rll90.h5m -w -m fv -m fv -o 1 -o 1 --fvmethod intbilin --checkmap --verify --var SH
       --verify --var SH -f map_ne30_rll90_fv_fv_intbilin.nc
  LABELS "mbtempest_remap;mbtempest_fvmethod"
  DEPENDS "")

add_baseline_test(NAME mbtempest_gold_ne30_rll90_fv_fv_intbilin
  OUTPUT map_ne30_rll90_fv_fv_intbilin.nc
  BASELINE gold_ne30_rll90_fv_fv_intbilin.nc
  LABELS "mbtempest_remap;mbtempest_fvmethod"
  DEPENDS mbtempest_remap_ne30_rll90_fv_fv_intbilin)

# Inverse distance
add_mbtempest_test(NAME mbtempest_remap_ne30_rll90_fv_fv_invdist
  ARGS -t 5 -l ne30.h5m -l rll90.h5m -w -m fv -m fv -o 1 -o 1 --fvmethod invdist --checkmap --verify --var SH
       --verify --var SH -f map_ne30_rll90_fv_fv_invdist.nc
  LABELS "mbtempest_remap;mbtempest_fvmethod"
  DEPENDS "")

add_baseline_test(NAME mbtempest_gold_ne30_rll90_fv_fv_invdist
  OUTPUT map_ne30_rll90_fv_fv_invdist.nc
  BASELINE gold_ne30_rll90_fv_fv_invdist.nc
  LABELS "mbtempest_remap;mbtempest_fvmethod"
  DEPENDS mbtempest_remap_ne30_rll90_fv_fv_invdist)

# --- Sources with a boundary ---------------------------------------------------------------
# recMeshOcn.h5m is an ocean mesh with a coastline. The native bilin/intbilin kernels certify
# their stencil only on a closed mesh; on a source with a boundary the TempestRemap kernels are
# used (serial result: TempestRemap's), so these must run, not refuse. A conservative map from
# such a source legitimately leaves coastal target rows short of one, which --checkmap reports
# but must not reject; a target with pieces and no weights is what it rejects.
#
# delaunay and invdist are deliberately absent. Both build a stencil by a nearest-neighbour
# search -- a kd-tree query per quadrature point for invdist, a panel triangulation for
# delaunay -- which presumes neighbours exist in every direction. At a coastline they do not,
# and TempestRemap's triangulation fallback then reaches a degenerate triangle and throws
# ("Points are close to colinear!", FiniteVolumeTools.cpp), failing the run outright on some
# platforms and not others. That is an upstream limitation on an open source, not a MOAB
# regression, so these two kernels are exercised only on the closed meshes above, where their
# stencil is well posed and the maps are reproducible.
foreach(fvmeth none bilin intbilin)
  add_mbtempest_test(NAME mbtempest_remap_recmeshocn_cs10_fv_fv_${fvmeth}
    ARGS -t 5 -l recMeshOcn.h5m -l cs10.h5m -w -m fv -m fv -o 1 -o 1 --fvmethod ${fvmeth} --checkmap
         -f map_recmeshocn_cs10_fv_fv_${fvmeth}.nc
    LABELS "mbtempest_remap;mbtempest_boundary"
    DEPENDS mbtempest_gen_cs10)
endforeach()

# The same sources with a boundary in parallel, where the reference kernels have to work from a
# coverage that the coastline and the partition cut both bite into. Every map here must still
# equal its serial map to the bit, which the conservative, bilinear and integrated-bilinear
# kernels manage with the halo the method asks for. (Delaunay is not here either: see the note
# on the serial boundary cases above.)
foreach(np 2 4)
  get_property(_bnd_have GLOBAL PROPERTY MBT_PARTITIONS)
  if(NOT "mbtempest_partition_recmeshocn_cs10_np${np}" IN_LIST _bnd_have)
    add_partition_test(NAME mbtempest_partition_recmeshocn_cs10_np${np}
      NPROCS ${np}
      TARGET cs10.h5m SOURCE recMeshOcn.h5m
      OUTPUT_TARGET cs10_part${np}_recmeshocn_cs10.h5m
      LABELS "mbtempest_remap;mbtempest_boundary"
      OUTPUT_INFERRED recMeshOcn_inferred${np}_recmeshocn_cs10.h5m
      DEPENDS mbtempest_gen_cs10)
  endif()
  foreach(fvmeth none bilin intbilin)
    add_mbtempest_mpi_test(NAME mbtempest_remap_recmeshocn_cs10_fv_fv_${fvmeth}_np${np}
      NPROCS ${np}
      ARGS -t 5 -l recMeshOcn_inferred${np}_recmeshocn_cs10.h5m -l cs10_part${np}_recmeshocn_cs10.h5m
           -w -m fv -m fv -o 1 -o 1 --fvmethod ${fvmeth} --checkmap
           -f map_recmeshocn_cs10_fv_fv_${fvmeth}_np${np}.nc
      LABELS "mbtempest_remap;mbtempest_boundary"
      DEPENDS mbtempest_partition_recmeshocn_cs10_np${np})
    add_map_compare_test(CHECK_FIELDS
      NAME mbtempest_compare_recmeshocn_cs10_fv_fv_${fvmeth}_serial_vs_np${np}
      MAP1 map_recmeshocn_cs10_fv_fv_${fvmeth}.nc
      MAP2 map_recmeshocn_cs10_fv_fv_${fvmeth}_np${np}.nc
      TOL 0.0
      LABELS "mbtempest_remap;mbtempest_boundary"
      DEPENDS "mbtempest_remap_recmeshocn_cs10_fv_fv_${fvmeth};mbtempest_remap_recmeshocn_cs10_fv_fv_${fvmeth}_np${np}")
  endforeach()
endforeach()

# --- RLL source for the Delaunay kernel ------------------------------------------------------
# The centroids of the first latitude ring around each pole are exactly co-circular, so the
# triangulation's diagonals there are fixed by the GLOBAL_ID rule alone, iterated to a fixed
# point; the serial-vs-parallel compares below are what prove that rule decomposition-free.
add_mbtempest_test(NAME mbtempest_remap_rll90_ne30_fv_fv_delaunay
  ARGS -t 5 -l rll90.h5m -l ne30.h5m -w -m fv -m fv -o 1 -o 1 --fvmethod delaunay --checkmap --verify --var SH
       -f map_rll90_ne30_fv_fv_delaunay.nc
  LABELS "mbtempest_remap;mbtempest_fvmethod")

# --- FV sub-methods in parallel ---------------------------------------------------------
# bilin/delaunay build their stencil from a dual mesh over the coverage (3 ghost layers, and
# they skip the intersection entirely); intbilin/invdist quadrature over the overlap. All four
# therefore reach for neighbour cells that may be owned elsewhere, and none of them had any
# parallel coverage. The serial-vs-np2 compares are the point: if a sub-method's stencil is
# assembled in a decomposition-dependent order, it shows up here and nowhere else.
foreach( fvmeth bilin delaunay intbilin invdist )
  add_mbtempest_mpi_test(NAME mbtempest_remap_ne30_rll90_fv_fv_${fvmeth}_np2
    NPROCS 2
    ARGS -t 5 -l ne30_inferred2_ne30_rll90.h5m -l rll90_part2_ne30_rll90.h5m -w -m fv -m fv -o 1 -o 1 --fvmethod ${fvmeth} --checkmap --verify --var SH
         -f map_ne30_rll90_fv_fv_${fvmeth}_np2.nc
    LABELS "mbtempest_remap"
    DEPENDS "mbtempest_partition_ne30_rll90_np2")

  add_map_compare_test(CHECK_FIELDS
    NAME mbtempest_compare_ne30_rll90_fv_fv_${fvmeth}_serial_vs_np2
    MAP1 ${MBTEMPEST_TEST_DIR}/map_ne30_rll90_fv_fv_${fvmeth}.nc
    MAP2 ${MBTEMPEST_TEST_DIR}/map_ne30_rll90_fv_fv_${fvmeth}_np2.nc
    TOL 0.0
    LABELS "mbtempest_parallel"
    DEPENDS "mbtempest_remap_ne30_rll90_fv_fv_${fvmeth};mbtempest_remap_ne30_rll90_fv_fv_${fvmeth}_np2")

  add_mbtempest_mpi_test(NAME mbtempest_remap_ne30_rll90_fv_fv_${fvmeth}_np4
    NPROCS 4
    ARGS -t 5 -l ne30_inferred4_ne30_rll90.h5m -l rll90_part4_ne30_rll90.h5m -w -m fv -m fv -o 1 -o 1 --fvmethod ${fvmeth} --checkmap --verify --var SH
         -f map_ne30_rll90_fv_fv_${fvmeth}_np4.nc
    LABELS "mbtempest_remap"
    DEPENDS "mbtempest_partition_ne30_rll90_np4")

  add_map_compare_test(CHECK_FIELDS
    NAME mbtempest_compare_ne30_rll90_fv_fv_${fvmeth}_serial_vs_np4
    MAP1 ${MBTEMPEST_TEST_DIR}/map_ne30_rll90_fv_fv_${fvmeth}.nc
    MAP2 ${MBTEMPEST_TEST_DIR}/map_ne30_rll90_fv_fv_${fvmeth}_np4.nc
    TOL 0.0
    LABELS "mbtempest_parallel"
    DEPENDS "mbtempest_remap_ne30_rll90_fv_fv_${fvmeth};mbtempest_remap_ne30_rll90_fv_fv_${fvmeth}_np4")
endforeach()

# For this mesh pair, box-based coverage supplies enough source cells even with
# zero ghost layers. Check the resulting map against serial; this is not a
# fixture with a deliberately truncated stencil and must not use WILL_FAIL.
foreach( fvmeth bilin )
  add_mbtempest_mpi_test(NAME mbtempest_remap_ne30_rll90_fv_fv_${fvmeth}_np2_noghost
    NPROCS 2
    ARGS -t 5 -l ne30_inferred2_ne30_rll90.h5m -l rll90_part2_ne30_rll90.h5m -w --checkmap -m fv -m fv -o 1 -o 1 --fvmethod ${fvmeth}
         --ghost 0 --verify --var SH -f map_ne30_rll90_fv_fv_${fvmeth}_np2_noghost.nc
    LABELS "mbtempest_fvmethod"
    DEPENDS "mbtempest_partition_ne30_rll90_np2")
  add_map_compare_test(CHECK_FIELDS
    NAME mbtempest_compare_ne30_rll90_fv_fv_${fvmeth}_serial_vs_np2_noghost
    MAP1 ${MBTEMPEST_TEST_DIR}/map_ne30_rll90_fv_fv_${fvmeth}.nc
    MAP2 ${MBTEMPEST_TEST_DIR}/map_ne30_rll90_fv_fv_${fvmeth}_np2_noghost.nc
    TOL 0.0
    LABELS "mbtempest_parallel"
    DEPENDS "mbtempest_remap_ne30_rll90_fv_fv_${fvmeth};mbtempest_remap_ne30_rll90_fv_fv_${fvmeth}_np2_noghost")
endforeach()

# Order-1 FV-FV at 4 ranks for the remaining mesh pairs that only had np2, so every FV-FV
# family in the matrix is checked at two different rank counts rather than one.
add_mbtempest_mpi_test(NAME mbtempest_remap_ne30_icod30_fv_fv_o1_np4
  NPROCS 4
  ARGS -t 5 -l ne30_inferred4_ne30_icod30.h5m -l icod30_part4_ne30_icod30.h5m -w --checkmap -m fv -m fv -o 1 -o 1 --verify --var SH
       -f map_ne30_icod30_fv_fv_o1_np4.nc
  LABELS "mbtempest_remap"
  DEPENDS "mbtempest_partition_ne30_icod30_np4")

add_map_compare_test(CHECK_FIELDS
  NAME mbtempest_compare_ne30_icod30_fv_fv_o1_serial_vs_np4
  MAP1 ${MBTEMPEST_TEST_DIR}/map_ne30_icod30_fv_fv_o1.nc
  MAP2 ${MBTEMPEST_TEST_DIR}/map_ne30_icod30_fv_fv_o1_np4.nc
  TOL 0.0
  LABELS "mbtempest_parallel"
  DEPENDS "mbtempest_remap_ne30_icod30_fv_fv_o1;mbtempest_remap_ne30_icod30_fv_fv_o1_np4")


# ==============================================================================
# Serial-vs-parallel at odd rank counts
# ==============================================================================
# RCB with 5 or 7 parts produces boxes that do not align with cube panels or with the mesh's
# own symmetries, so coverage, ownership and halo-certificate defects that even rank counts can
# hide show up here. Same standard as everywhere else: TOL 0.0 on weights AND fields, and every
# remap runs --checkmap so an inconsistent map fails before the compare ever runs.
#
# add_bfb_parallel_case(CASE <name> NPROCS n SOURCE src.h5m TARGET tgt.h5m SERIAL_MAP map.nc
#                       ARGS <remap args after the -l pair> [LABELS ...])
# registers the partition (per-test inferred name, see run_partition.cmake), the parallel remap
# and the compare against the serial map. The serial remap test producing SERIAL_MAP must exist.
macro(add_bfb_parallel_case)
  cmake_parse_arguments(BP "" "CASE;NPROCS;SOURCE;TARGET;SERIAL_MAP;SERIAL_TEST;PAIR" "ARGS;LABELS" ${ARGN})
  # Registered at every rank count: the launcher oversubscribes (the runners and CI set the
  # OpenMPI/PRRTE oversubscribe variables), and PROCESSORS lets ctest -j throttle. Gating on the
  # host's core count silently dropped every np5/np7 and SE-target case on small machines and in CI.
  string(REGEX REPLACE "\\.h5m$" "" _bp_src "${BP_SOURCE}")
  string(REGEX REPLACE "\\.h5m$" "" _bp_tgt "${BP_TARGET}")
  # PAIR names an existing partition to reuse (a pair already partitioned elsewhere in this
  # file under a different test name); otherwise the pair is named after its two meshes.
  if(BP_PAIR)
    set(_bp_pair "${BP_PAIR}")
  else()
    set(_bp_pair "${_bp_src}_${_bp_tgt}")
  endif()
  # Every generated input is named for the test that writes it: two pairs partitioning the
  # same target into the same number of parts must not race on one file under ctest -j.
  set(_bp_tgt_part "${_bp_tgt}_part${BP_NPROCS}_${_bp_pair}.h5m")
  set(_bp_src_inf  "${_bp_src}_inferred${BP_NPROCS}_${_bp_pair}.h5m")
  get_property(_bp_have GLOBAL PROPERTY MBT_PARTITIONS)
  if(NOT "mbtempest_partition_${_bp_pair}_np${BP_NPROCS}" IN_LIST _bp_have)
    add_partition_test(NAME mbtempest_partition_${_bp_pair}_np${BP_NPROCS}
      NPROCS ${BP_NPROCS}
      TARGET ${BP_TARGET} SOURCE ${BP_SOURCE}
      OUTPUT_TARGET ${_bp_tgt_part}
      LABELS "mbtempest_remap;mbtempest_oddranks"
      OUTPUT_INFERRED ${_bp_src_inf})
  endif()
  add_mbtempest_mpi_test(NAME mbtempest_remap_${BP_CASE}_np${BP_NPROCS}
    NPROCS ${BP_NPROCS}
    ARGS -t 5 -l ${_bp_src_inf} -l ${_bp_tgt_part} ${BP_ARGS} -f map_${BP_CASE}_np${BP_NPROCS}.nc
    LABELS "mbtempest_remap;mbtempest_oddranks;${BP_LABELS}"
    DEPENDS "mbtempest_partition_${_bp_pair}_np${BP_NPROCS}")
  add_map_compare_test(CHECK_FIELDS
    NAME mbtempest_compare_${BP_CASE}_serial_vs_np${BP_NPROCS}
    MAP1 ${MBTEMPEST_TEST_DIR}/${BP_SERIAL_MAP}
    MAP2 ${MBTEMPEST_TEST_DIR}/map_${BP_CASE}_np${BP_NPROCS}.nc
    TOL 0.0
    LABELS "mbtempest_parallel;mbtempest_oddranks;${BP_LABELS}"
    DEPENDS "${BP_SERIAL_TEST};mbtempest_remap_${BP_CASE}_np${BP_NPROCS}")
endmacro()

foreach(np 5 7)
  # order-1 conservative, CS -> RLL and RLL -> CS
  add_bfb_parallel_case(CASE ne30_rll90_fv_fv_o1 NPROCS ${np} SOURCE ne30.h5m TARGET rll90.h5m
    SERIAL_MAP map_ne30_rll90_fv_fv_o1.nc SERIAL_TEST mbtempest_remap_ne30_rll90_fv_fv_o1
    ARGS -w --checkmap -m fv -m fv -o 1 -o 1 --verify --var SH)
  add_bfb_parallel_case(CASE rll90_ne30_fv_fv_o1 NPROCS ${np} SOURCE rll90.h5m TARGET ne30.h5m
    SERIAL_MAP map_rll90_ne30_fv_fv_o1.nc SERIAL_TEST mbtempest_remap_rll90_ne30_fv_fv_o1
    ARGS -w --checkmap -m fv -m fv -o 1 -o 1 --verify --var SH)
  # higher-order conservative, CS -> ICOD
  foreach(ord 2 4)
    add_bfb_parallel_case(CASE ne30_icod30_fv_fv_o${ord} NPROCS ${np} SOURCE ne30.h5m TARGET icod30.h5m
      SERIAL_MAP map_ne30_icod30_fv_fv_o${ord}.nc SERIAL_TEST mbtempest_remap_ne30_icod30_fv_fv_o${ord}
      ARGS -w --checkmap -m fv -m fv -o ${ord} -o ${ord} --verify --var SH)
  endforeach()
  # the four FV sub-methods
  foreach(fvmeth bilin delaunay intbilin invdist)
    add_bfb_parallel_case(CASE ne30_rll90_fv_fv_${fvmeth} NPROCS ${np} SOURCE ne30.h5m TARGET rll90.h5m
      SERIAL_MAP map_ne30_rll90_fv_fv_${fvmeth}.nc SERIAL_TEST mbtempest_remap_ne30_rll90_fv_fv_${fvmeth}
      LABELS "mbtempest_fvmethod"
      ARGS -w --checkmap -m fv -m fv -o 1 -o 1 --fvmethod ${fvmeth} --verify --var SH)
  endforeach()
  # Delaunay with the co-circular polar rings of an RLL source
  add_bfb_parallel_case(CASE rll90_ne30_fv_fv_delaunay NPROCS ${np} SOURCE rll90.h5m TARGET ne30.h5m
    SERIAL_MAP map_rll90_ne30_fv_fv_delaunay.nc SERIAL_TEST mbtempest_remap_rll90_ne30_fv_fv_delaunay
    LABELS "mbtempest_fvmethod"
    ARGS -w --checkmap -m fv -m fv -o 1 -o 1 --fvmethod delaunay --verify --var SH)
  # CGLL source -> FV target
  add_bfb_parallel_case(CASE cgll_fv_o4_o1 NPROCS ${np} SOURCE ne30_se_o4.h5m TARGET rll90.h5m PAIR se_cgll_fv
    SERIAL_MAP map_cgll_fv_o4_o1.nc SERIAL_TEST mbtempest_remap_cgll_fv_o4_o1
    LABELS "mbtempest_se"
    ARGS -w -m cgll -m fv -o 4 -o 1 -g GLOBAL_DOFS -g GLOBAL_ID --verify --var SH)
endforeach()

# Delaunay with an RLL source at two ranks as well (the pair is partitioned above).
add_bfb_parallel_case(CASE rll90_ne30_fv_fv_delaunay NPROCS 2 SOURCE rll90.h5m TARGET ne30.h5m
  SERIAL_MAP map_rll90_ne30_fv_fv_delaunay.nc SERIAL_TEST mbtempest_remap_rll90_ne30_fv_fv_delaunay
  LABELS "mbtempest_fvmethod"
  ARGS -w --checkmap -m fv -m fv -o 1 -o 1 --fvmethod delaunay --verify --var SH)

# ------------------------------------------------------------------------------
# Spectral-element TARGETS in parallel, at every rank count.
#
# A GLL target is where the parallel map genuinely needs assembly: the kernels sample the target
# basis at overlap quadrature points, so pieces whose target lives elsewhere are integrated by
# their owner and exchanged (ExchangeGhostPiecePayload), and continuous rows are summed across
# ranks in element GLOBAL_ID order with the node's owner emitting them (GllRowAssembler). Every
# case below must equal its serial map to the bit, weights and fields, and pass --checkmap: the
# consistency check runs over owned rows, the conservation check reduces columns by global id.
# ------------------------------------------------------------------------------
foreach(np 2 4 5 7)
  # FV -> CGLL (LinearRemapFVtoGLL_MOAB), o1 and o2 source
  add_bfb_parallel_case(CASE fv_cgll_o1_o4 NPROCS ${np} SOURCE rll90.h5m TARGET ne30_se_o4.h5m
    SERIAL_MAP map_fv_cgll_o1_o4.nc SERIAL_TEST mbtempest_remap_fv_cgll_o1_o4
    LABELS "mbtempest_se"
    ARGS -w --checkmap -m fv -m cgll -o 1 -o 4 -g GLOBAL_ID -g GLOBAL_DOFS --verify --var SV)
  add_bfb_parallel_case(CASE fv_cgll_o2_o4 NPROCS ${np} SOURCE ne30.h5m TARGET ne30_se_o4.h5m
    SERIAL_MAP map_fv_cgll_o2_o4.nc SERIAL_TEST mbtempest_remap_fv_cgll_o2_o4
    LABELS "mbtempest_se"
    ARGS -w --checkmap -m fv -m cgll -o 2 -o 4 -g GLOBAL_ID -g GLOBAL_DOFS --verify --var SV)
  # CGLL -> CGLL and DGLL -> CGLL (LinearRemapGLLtoGLL2_MOAB)
  add_bfb_parallel_case(CASE cgll_cgll_o4_o4 NPROCS ${np} SOURCE ne30_se_o4.h5m TARGET ne25_se_o4.h5m
    SERIAL_MAP map_cgll_cgll_o4_o4.nc SERIAL_TEST mbtempest_remap_cgll_cgll_o4_o4
    LABELS "mbtempest_se"
    ARGS -w --checkmap -m cgll -m cgll -o 4 -o 4 -g GLOBAL_DOFS -g GLOBAL_DOFS --verify --var SV)
  add_bfb_parallel_case(CASE cgll_cgll_o4_o4_noconserve NPROCS ${np} SOURCE ne30_se_o4.h5m TARGET ne25_se_o4.h5m
    SERIAL_MAP map_cgll_cgll_o4_o4_noconserve.nc SERIAL_TEST mbtempest_remap_cgll_cgll_o4_o4_noconserve
    LABELS "mbtempest_se"
    ARGS -w --checkmap -m cgll -m cgll -o 4 -o 4 -g GLOBAL_DOFS -g GLOBAL_DOFS --noconserve --verify --var SV)
  add_bfb_parallel_case(CASE dgll_cgll_o4_o4 NPROCS ${np} SOURCE ne30_se_o4.h5m TARGET ne25_se_o4.h5m
    SERIAL_MAP map_dgll_cgll_o4_o4.nc SERIAL_TEST mbtempest_remap_dgll_cgll_o4_o4
    LABELS "mbtempest_se;mbtempest_dgll"
    ARGS -w --checkmap -m dgll -m cgll -o 4 -o 4 -g DGLOBAL_DOFS -g GLOBAL_DOFS --verify --var SV)
  add_bfb_parallel_case(CASE dgll_dgll_o4_o4 NPROCS ${np} SOURCE ne30_se_o4.h5m TARGET ne25_se_o4.h5m
    SERIAL_MAP map_dgll_dgll_o4_o4.nc SERIAL_TEST mbtempest_remap_dgll_dgll_o4_o4
    LABELS "mbtempest_se;mbtempest_dgll"
    ARGS -w --checkmap -m dgll -m dgll -o 4 -o 4 -g DGLOBAL_DOFS -g DGLOBAL_DOFS --verify --var SV)
  add_bfb_parallel_case(CASE cgll_dgll_o4_o4 NPROCS ${np} SOURCE ne30_se_o4.h5m TARGET ne25_se_o4.h5m
    SERIAL_MAP map_cgll_dgll_o4_o4.nc SERIAL_TEST mbtempest_remap_cgll_dgll_o4_o4
    LABELS "mbtempest_se;mbtempest_dgll"
    ARGS -w --checkmap -m cgll -m dgll -o 4 -o 4 -g GLOBAL_DOFS -g DGLOBAL_DOFS --verify --var SV)
  add_bfb_parallel_case(CASE cgll_cgll_o2_o2 NPROCS ${np} SOURCE ne30_se_o2.h5m TARGET ne25_se_o2.h5m
    SERIAL_MAP map_cgll_cgll_o2_o2.nc SERIAL_TEST mbtempest_remap_cgll_cgll_o2_o2
    LABELS "mbtempest_se"
    ARGS -w --checkmap -m cgll -m cgll -o 2 -o 2 -g GLOBAL_DOFS -g GLOBAL_DOFS --verify --var SV)
  add_bfb_parallel_case(CASE dgll_dgll_o2_o2 NPROCS ${np} SOURCE ne30_se_o2.h5m TARGET ne25_se_o2.h5m
    SERIAL_MAP map_dgll_dgll_o2_o2.nc SERIAL_TEST mbtempest_remap_dgll_dgll_o2_o2
    LABELS "mbtempest_se;mbtempest_dgll"
    ARGS -w --checkmap -m dgll -m dgll -o 2 -o 2 -g DGLOBAL_DOFS -g DGLOBAL_DOFS --verify --var SV)
  add_bfb_parallel_case(CASE dgll_cgll_o2_o2 NPROCS ${np} SOURCE ne30_se_o2.h5m TARGET ne25_se_o2.h5m
    SERIAL_MAP map_dgll_cgll_o2_o2.nc SERIAL_TEST mbtempest_remap_dgll_cgll_o2_o2
    LABELS "mbtempest_se;mbtempest_dgll"
    ARGS -w --checkmap -m dgll -m cgll -o 2 -o 2 -g DGLOBAL_DOFS -g GLOBAL_DOFS --verify --var SV)
  add_bfb_parallel_case(CASE cgll_dgll_o2_o2 NPROCS ${np} SOURCE ne30_se_o2.h5m TARGET ne25_se_o2.h5m
    SERIAL_MAP map_cgll_dgll_o2_o2.nc SERIAL_TEST mbtempest_remap_cgll_dgll_o2_o2
    LABELS "mbtempest_se;mbtempest_dgll"
    ARGS -w --checkmap -m cgll -m dgll -o 2 -o 2 -g GLOBAL_DOFS -g DGLOBAL_DOFS --verify --var SV)
  # discontinuous targets: element-local rows, but the piece exchange is still needed
  add_bfb_parallel_case(CASE fv_dgll_o1_o4 NPROCS ${np} SOURCE rll90.h5m TARGET ne30_se_o4.h5m
    SERIAL_MAP map_fv_dgll_o1_o4.nc SERIAL_TEST mbtempest_remap_fv_dgll_o1_o4
    LABELS "mbtempest_se;mbtempest_dgll"
    ARGS -w --checkmap -m fv -m dgll -o 1 -o 4 -g GLOBAL_ID -g DGLOBAL_DOFS --verify --var SV)
  add_bfb_parallel_case(CASE dgll_fv_o4_o1 NPROCS ${np} SOURCE ne30_se_o4.h5m TARGET rll90.h5m PAIR se_cgll_fv
    SERIAL_MAP map_dgll_fv_o4_o1.nc SERIAL_TEST mbtempest_remap_dgll_fv_o4_o1
    LABELS "mbtempest_se;mbtempest_dgll"
    ARGS -w --checkmap -m dgll -m fv -o 4 -o 1 -g DGLOBAL_DOFS -g GLOBAL_ID --verify --var SV)
  # CGLL -> FV at order 2 (np2 exists above with a hand-written partition)
  if(NOT ${np} EQUAL 2)
    add_bfb_parallel_case(CASE cgll_fv_o2_o1 NPROCS ${np} SOURCE ne30_se_o2.h5m TARGET rll90.h5m PAIR se_cgll_o2_fv
      SERIAL_MAP map_cgll_fv_o2_o1.nc SERIAL_TEST mbtempest_remap_cgll_fv_o2_o1
      LABELS "mbtempest_se"
      ARGS -w --checkmap -m cgll -m fv -o 2 -o 1 -g GLOBAL_DOFS -g GLOBAL_ID --verify --var SH)
  endif()
endforeach()

# ==============================================================================
# Category 7: Monotonicity Tests
# ==============================================================================

add_mbtempest_test(NAME mbtempest_remap_ne30_rll90_fv_fv_mono1
  ARGS -t 5 -l ne30.h5m -l rll90.h5m -w --checkmap -m fv -m fv -o 1 -o 1 --monotonicity 1
       --verify --var SH -f map_ne30_rll90_fv_fv_mono1.nc
  LABELS "mbtempest_remap;mbtempest_options"
  DEPENDS "")

add_baseline_test(NAME mbtempest_gold_ne30_rll90_fv_fv_mono1
  OUTPUT map_ne30_rll90_fv_fv_mono1.nc
  BASELINE gold_ne30_rll90_fv_fv_mono1.nc
  LABELS "mbtempest_remap;mbtempest_options"
  DEPENDS mbtempest_remap_ne30_rll90_fv_fv_mono1)

# Note: --monotonicity 2 and 3 are only valid for SE (CGLL/DGLL) discretizations,
# not for FV-FV. These tests use CGLL source with SE-tagged mesh.

add_mbtempest_test(NAME mbtempest_remap_cgll_fv_o4_o1_mono2
  ARGS -t 5 -l ne30_se_o4.h5m -l rll90.h5m -w -m cgll -m fv -o 4 -o 1
       -g GLOBAL_DOFS -g GLOBAL_ID --monotonicity 2 --verify --var SV
       -f map_cgll_fv_o4_o1_mono2.nc
  LABELS "mbtempest_remap;mbtempest_options;mbtempest_se"
  DEPENDS "mbtempest_se_convert_cs30_o4")

add_baseline_test(NAME mbtempest_gold_cgll_fv_o4_o1_mono2
  OUTPUT map_cgll_fv_o4_o1_mono2.nc
  BASELINE gold_cgll_fv_o4_o1_mono2.nc
  LABELS "mbtempest_remap;mbtempest_options;mbtempest_se"
  DEPENDS mbtempest_remap_cgll_fv_o4_o1_mono2)

add_mbtempest_test(NAME mbtempest_remap_cgll_fv_o4_o1_mono3
  ARGS -t 5 -l ne30_se_o4.h5m -l rll90.h5m -w -m cgll -m fv -o 4 -o 1
       -g GLOBAL_DOFS -g GLOBAL_ID --monotonicity 3 --verify --var SV
       -f map_cgll_fv_o4_o1_mono3.nc
  LABELS "mbtempest_remap;mbtempest_options;mbtempest_se"
  DEPENDS "mbtempest_se_convert_cs30_o4")

add_baseline_test(NAME mbtempest_gold_cgll_fv_o4_o1_mono3
  OUTPUT map_cgll_fv_o4_o1_mono3.nc
  BASELINE gold_cgll_fv_o4_o1_mono3.nc
  LABELS "mbtempest_remap;mbtempest_options;mbtempest_se"
  DEPENDS mbtempest_remap_cgll_fv_o4_o1_mono3)

# ==============================================================================
# Category 8: CAAS Limiter Tests
# ==============================================================================

add_mbtempest_test(NAME mbtempest_remap_ne30_rll90_fv_fv_caas1
  ARGS -t 5 -l ne30.h5m -l rll90.h5m -w --checkmap -m fv -m fv -o 1 -o 1 --limiter 1
       --verify --var SH -f map_ne30_rll90_fv_fv_caas1.nc
  LABELS "mbtempest_remap;mbtempest_options"
  DEPENDS "")

add_baseline_test(NAME mbtempest_gold_ne30_rll90_fv_fv_caas1
  OUTPUT map_ne30_rll90_fv_fv_caas1.nc
  BASELINE gold_ne30_rll90_fv_fv_caas1.nc
  LABELS "mbtempest_remap;mbtempest_options"
  DEPENDS mbtempest_remap_ne30_rll90_fv_fv_caas1)

add_mbtempest_test(NAME mbtempest_remap_ne30_rll90_fv_fv_caas2
  ARGS -t 5 -l ne30.h5m -l rll90.h5m -w --checkmap -m fv -m fv -o 1 -o 1 --limiter 2
       --verify --var SH -f map_ne30_rll90_fv_fv_caas2.nc
  LABELS "mbtempest_remap;mbtempest_options"
  DEPENDS "")

add_baseline_test(NAME mbtempest_gold_ne30_rll90_fv_fv_caas2
  OUTPUT map_ne30_rll90_fv_fv_caas2.nc
  BASELINE gold_ne30_rll90_fv_fv_caas2.nc
  LABELS "mbtempest_remap;mbtempest_options"
  DEPENDS mbtempest_remap_ne30_rll90_fv_fv_caas2)

add_mbtempest_test(NAME mbtempest_remap_ne30_rll90_fv_fv_caas3
  ARGS -t 5 -l ne30.h5m -l rll90.h5m -w --checkmap -m fv -m fv -o 1 -o 1 --limiter 3
       --verify --var SH -f map_ne30_rll90_fv_fv_caas3.nc
  LABELS "mbtempest_remap;mbtempest_options"
  DEPENDS "")

add_baseline_test(NAME mbtempest_gold_ne30_rll90_fv_fv_caas3
  OUTPUT map_ne30_rll90_fv_fv_caas3.nc
  BASELINE gold_ne30_rll90_fv_fv_caas3.nc
  LABELS "mbtempest_remap;mbtempest_options"
  DEPENDS mbtempest_remap_ne30_rll90_fv_fv_caas3)

add_mbtempest_test(NAME mbtempest_remap_ne30_rll90_fv_fv_caas4
  ARGS -t 5 -l ne30.h5m -l rll90.h5m -w --checkmap -m fv -m fv -o 1 -o 1 --limiter 4
       --verify --var SH -f map_ne30_rll90_fv_fv_caas4.nc
  LABELS "mbtempest_remap;mbtempest_options"
  DEPENDS "")

add_baseline_test(NAME mbtempest_gold_ne30_rll90_fv_fv_caas4
  OUTPUT map_ne30_rll90_fv_fv_caas4.nc
  BASELINE gold_ne30_rll90_fv_fv_caas4.nc
  LABELS "mbtempest_remap;mbtempest_options"
  DEPENDS mbtempest_remap_ne30_rll90_fv_fv_caas4)

# ==============================================================================
# Category 9: Advanced Options
# ==============================================================================

# Gnomonic projection
add_mbtempest_test(NAME mbtempest_remap_ne30_rll90_gnomonic
  ARGS -t 5 -l ne30.h5m -l rll90.h5m -w --checkmap -m fv -m fv -o 1 -o 1 --gnomonic
       --verify --var SH -f map_ne30_rll90_gnomonic.nc
  LABELS "mbtempest_remap;mbtempest_options"
  DEPENDS "")

add_baseline_test(NAME mbtempest_gold_ne30_rll90_gnomonic
  OUTPUT map_ne30_rll90_gnomonic.nc
  BASELINE gold_ne30_rll90_gnomonic.nc
  LABELS "mbtempest_remap;mbtempest_options"
  DEPENDS mbtempest_remap_ne30_rll90_gnomonic)

# --- Gnomonic coverage in parallel -------------------------------------------
#
# The gnomonic path used to be exercised only by the serial test above, yet it is what the
# E3SM MOAB coupler uses for every map that asks for no source ghost layers. Coverage-set
# membership is a parallel-only concept -- the per-rank boxes, and the margin applied to
# them, do not exist on one rank -- so a serial test cannot see a defect in it. A margin
# widening that also loosened the per-pair intersection filter therefore reached production
# unnoticed and admitted source cells belonging to other gnomonic panels.
#
# The partitions from Category 2 are reused: partitioning does not depend on --gnomonic.
add_mbtempest_mpi_test(NAME mbtempest_remap_ne30_rll90_gnomonic_np2
  NPROCS 2
  ARGS -t 5 -l ne30_inferred2_ne30_rll90.h5m -l rll90_part2_ne30_rll90.h5m -w --checkmap
       -m fv -m fv -o 1 -o 1 --gnomonic --verify --var SH
       -f map_ne30_rll90_gnomonic_np2.nc
  LABELS "mbtempest_remap;mbtempest_options"
  DEPENDS "mbtempest_partition_ne30_rll90_np2")

add_mbtempest_mpi_test(NAME mbtempest_remap_ne30_rll90_gnomonic_np4
  NPROCS 4
  ARGS -t 5 -l ne30_inferred4_ne30_rll90.h5m -l rll90_part4_ne30_rll90.h5m -w --checkmap
       -m fv -m fv -o 1 -o 1 --gnomonic --verify --var SH
       -f map_ne30_rll90_gnomonic_np4.nc
  LABELS "mbtempest_remap;mbtempest_options"
  DEPENDS "mbtempest_partition_ne30_rll90_np4")

add_map_compare_test(CHECK_FIELDS
  NAME mbtempest_compare_ne30_rll90_gnomonic_serial_vs_np2
  MAP1 ${MBTEMPEST_TEST_DIR}/map_ne30_rll90_gnomonic.nc
  MAP2 ${MBTEMPEST_TEST_DIR}/map_ne30_rll90_gnomonic_np2.nc
  TOL 0.0
  LABELS "mbtempest_parallel;mbtempest_options"
  DEPENDS "mbtempest_remap_ne30_rll90_gnomonic;mbtempest_remap_ne30_rll90_gnomonic_np2")

add_map_compare_test(CHECK_FIELDS
  NAME mbtempest_compare_ne30_rll90_gnomonic_serial_vs_np4
  MAP1 ${MBTEMPEST_TEST_DIR}/map_ne30_rll90_gnomonic.nc
  MAP2 ${MBTEMPEST_TEST_DIR}/map_ne30_rll90_gnomonic_np4.nc
  TOL 0.0
  LABELS "mbtempest_parallel;mbtempest_options"
  DEPENDS "mbtempest_remap_ne30_rll90_gnomonic;mbtempest_remap_ne30_rll90_gnomonic_np4")

# --- High-rank case, sized to the machine ------------------------------------
#
# Two and four ranks are too coarse for partition-dependent geometry: such a defect only
# shows when a partition cut actually slices through a chain of intersection nodes, and with
# one or three cuts it usually does not. The failures that drove this work needed tens of
# ranks. Take whatever the machine offers rather than hard-coding a count, with a floor
# (below 8 there is nothing here that np4 does not already cover) and a ceiling (beyond 16
# the rll90 partitions get too small to be meaningful, and CI time suffers).
set(MBT_MAXPROCS 8)
if(DEFINED MPIEXEC_MAX_NUMPROCS AND MPIEXEC_MAX_NUMPROCS GREATER ${MBT_MAXPROCS})
  set(MBT_MAXPROCS ${MPIEXEC_MAX_NUMPROCS})
endif()
if(MBT_MAXPROCS GREATER 16)
  set(MBT_MAXPROCS 16)
endif()

# Whether these tests exist, and at how many ranks, depends on the machine, so they are kept
# out of the suite manifest (see _mbt_record): they are CTest-only.
if(DEFINED MPIEXEC_MAX_NUMPROCS AND MPIEXEC_MAX_NUMPROCS GREATER_EQUAL ${MBT_MAXPROCS})
  message(STATUS "mbtempest regression: high-rank coverage tests at ${MBT_MAXPROCS} ranks")
  set(MBT_RECORD_SUSPENDED TRUE)

  add_partition_test(NAME mbtempest_partition_ne30_rll90_npmax
    NPROCS ${MBT_MAXPROCS}
    TARGET rll90.h5m SOURCE ne30.h5m
    OUTPUT_TARGET rll90_partmax_ne30_rll90.h5m
    LABELS "mbtempest_remap"
    OUTPUT_INFERRED ne30_inferredmax_ne30_rll90.h5m)

  add_mbtempest_mpi_test(NAME mbtempest_remap_ne30_rll90_gnomonic_npmax
    NPROCS ${MBT_MAXPROCS}
    ARGS -t 5 -l ne30_inferredmax_ne30_rll90.h5m -l rll90_partmax_ne30_rll90.h5m -w --checkmap
         -m fv -m fv -o 1 -o 1 --gnomonic --verify --var SH
         -f map_ne30_rll90_gnomonic_npmax.nc
    LABELS "mbtempest_remap;mbtempest_options"
    DEPENDS "mbtempest_partition_ne30_rll90_npmax")

  # 3D coverage at the same rank count, so a failure can be pinned on the coverage method
  # rather than merely on the higher rank count.
  add_mbtempest_mpi_test(NAME mbtempest_remap_ne30_rll90_box3d_npmax
    NPROCS ${MBT_MAXPROCS}
    ARGS -t 5 -l ne30_inferredmax_ne30_rll90.h5m -l rll90_partmax_ne30_rll90.h5m -w --checkmap
         -m fv -m fv -o 1 -o 1 --verify --var SH
         -f map_ne30_rll90_box3d_npmax.nc
    LABELS "mbtempest_remap;mbtempest_options"
    DEPENDS "mbtempest_partition_ne30_rll90_npmax")

  add_map_compare_test(CHECK_FIELDS
    NAME mbtempest_compare_ne30_rll90_gnomonic_serial_vs_npmax
    MAP1 ${MBTEMPEST_TEST_DIR}/map_ne30_rll90_gnomonic.nc
    MAP2 ${MBTEMPEST_TEST_DIR}/map_ne30_rll90_gnomonic_npmax.nc
    TOL 0.0
    LABELS "mbtempest_parallel;mbtempest_options"
    DEPENDS "mbtempest_remap_ne30_rll90_gnomonic;mbtempest_remap_ne30_rll90_gnomonic_npmax")

  # The PEM analogue, and the sharpest of the set: the same map built on two different
  # non-trivial decompositions. A gold-file comparison at a fixed rank count cannot detect
  # a map that depends on the rank count; only comparing two decompositions can.
  add_map_compare_test(CHECK_FIELDS
    NAME mbtempest_compare_ne30_rll90_gnomonic_np2_vs_npmax
    MAP1 ${MBTEMPEST_TEST_DIR}/map_ne30_rll90_gnomonic_np2.nc
    MAP2 ${MBTEMPEST_TEST_DIR}/map_ne30_rll90_gnomonic_npmax.nc
    TOL 0.0
    LABELS "mbtempest_parallel;mbtempest_options"
    DEPENDS "mbtempest_remap_ne30_rll90_gnomonic_np2;mbtempest_remap_ne30_rll90_gnomonic_npmax")

  # The two coverage methods migrate different source cells, but must build the same map:
  # coverage decides what a rank can see, never what the weights are.
  add_map_compare_test(CHECK_FIELDS
    NAME mbtempest_compare_ne30_rll90_gnomonic_vs_box3d_npmax
    MAP1 ${MBTEMPEST_TEST_DIR}/map_ne30_rll90_gnomonic_npmax.nc
    MAP2 ${MBTEMPEST_TEST_DIR}/map_ne30_rll90_box3d_npmax.nc
    TOL 0.0
    LABELS "mbtempest_parallel;mbtempest_options"
    DEPENDS "mbtempest_remap_ne30_rll90_gnomonic_npmax;mbtempest_remap_ne30_rll90_box3d_npmax")
  unset(MBT_RECORD_SUSPENDED)
endif()

# Advancing front algorithm
add_mbtempest_test(NAME mbtempest_remap_ne30_rll90_advfront
  ARGS -t 5 -l ne30.h5m -l rll90.h5m -w --checkmap -m fv -m fv -o 1 -o 1 --advfront
       --verify --var SH -f map_ne30_rll90_advfront.nc
  LABELS "mbtempest_remap;mbtempest_options"
  DEPENDS "")

add_baseline_test(NAME mbtempest_gold_ne30_rll90_advfront
  OUTPUT map_ne30_rll90_advfront.nc
  BASELINE gold_ne30_rll90_advfront.nc
  LABELS "mbtempest_remap;mbtempest_options"
  DEPENDS mbtempest_remap_ne30_rll90_advfront)

# No conservation
add_mbtempest_test(NAME mbtempest_remap_ne30_rll90_noconserve
  ARGS -t 5 -l ne30.h5m -l rll90.h5m -w --checkmap -m fv -m fv -o 1 -o 1 --noconserve
       --verify --var SH -f map_ne30_rll90_noconserve.nc
  LABELS "mbtempest_remap;mbtempest_options"
  DEPENDS "")

add_baseline_test(NAME mbtempest_gold_ne30_rll90_noconserve
  OUTPUT map_ne30_rll90_noconserve.nc
  BASELINE gold_ne30_rll90_noconserve.nc
  LABELS "mbtempest_remap;mbtempest_options"
  DEPENDS mbtempest_remap_ne30_rll90_noconserve)

# Enforce convexity
add_mbtempest_test(NAME mbtempest_remap_ne30_rll90_convexity
  ARGS -t 5 -l ne30.h5m -l rll90.h5m -w --checkmap -m fv -m fv -o 1 -o 1 --enforce_convexity
       --verify --var SH -f map_ne30_rll90_convexity.nc
  LABELS "mbtempest_remap;mbtempest_options"
  DEPENDS "")

add_baseline_test(NAME mbtempest_gold_ne30_rll90_convexity
  OUTPUT map_ne30_rll90_convexity.nc
  BASELINE gold_ne30_rll90_convexity.nc
  LABELS "mbtempest_remap;mbtempest_options"
  DEPENDS mbtempest_remap_ne30_rll90_convexity)

# No --nobubble case: every MOAB map is generated with the bubble, so the spectral-element nodal
# areas sum to the face areas and FV-SE / SE-SE maps are consistent and conservative at once.

# Sparse constraints
add_mbtempest_test(NAME mbtempest_remap_ne30_rll90_sparse
  ARGS -t 5 -l ne30.h5m -l rll90.h5m -w --checkmap -m fv -m fv -o 1 -o 1 --sparseconstraints
       --verify --var SH -f map_ne30_rll90_sparse.nc
  LABELS "mbtempest_remap;mbtempest_options"
  DEPENDS "")

add_baseline_test(NAME mbtempest_gold_ne30_rll90_sparse
  OUTPUT map_ne30_rll90_sparse.nc
  BASELINE gold_ne30_rll90_sparse.nc
  LABELS "mbtempest_remap;mbtempest_options"
  DEPENDS mbtempest_remap_ne30_rll90_sparse)

# Volumetric projection (only valid for FV→CGLL or FV→DGLL, not FV→FV)
add_mbtempest_test(NAME mbtempest_remap_fv_cgll_volumetric
  ARGS -t 5 -l rll90.h5m -l ne30_se_o4.h5m -w -m fv -m cgll -o 1 -o 4
       -g GLOBAL_ID -g GLOBAL_DOFS --volumetric --verify --var SV
       -f map_fv_cgll_volumetric.nc
  LABELS "mbtempest_remap;mbtempest_options;mbtempest_se"
  DEPENDS "mbtempest_se_convert_cs30_o4")

add_baseline_test(NAME mbtempest_gold_fv_cgll_volumetric
  OUTPUT map_fv_cgll_volumetric.nc
  BASELINE gold_fv_cgll_volumetric.nc
  LABELS "mbtempest_remap;mbtempest_options;mbtempest_se"
  DEPENDS mbtempest_remap_fv_cgll_volumetric)

# ==============================================================================
# Category 10: Convergence Analysis
#   Each convergence test runs mbtempest at two different mesh resolutions (or
#   discretization orders) and verifies that the L_inf error decreases.
#   The test is a single shell command that runs both cases and compares.
# ==============================================================================

set(CONV_SCRIPT ${CMAKE_CURRENT_SOURCE_DIR}/run_convergence_test.sh)

# Helper macro: run mbtempest at two configurations and verify error decreases.
# The bash script runs both, extracts L_inf error, and compares.
# Usage: add_convergence_test(NAME name
#          COARSE_ARGS "arg1;arg2;..." FINE_ARGS "arg1;arg2;..." [DEPENDS ...])
macro(add_convergence_test)
  cmake_parse_arguments(CV "" "NAME" "COARSE_ARGS;FINE_ARGS;LABELS;DEPENDS" ${ARGN})
  if(MOAB_HAVE_MPI AND MPI_FOUND)
    set(_mpi_prefix "${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 1")
  else()
    set(_mpi_prefix "")
  endif()
  add_test(NAME ${CV_NAME}
    COMMAND bash ${CONV_SCRIPT} ${CV_NAME} ${MBTEMPEST_EXE} "${_mpi_prefix}"
            -- ${CV_COARSE_ARGS} -- ${CV_FINE_ARGS}
    WORKING_DIRECTORY ${MBTEMPEST_TEST_DIR}
  )
  set_tests_properties(${CV_NAME} PROPERTIES
    LABELS "mbtempest;mbtempest_convergence;${CV_LABELS}"
    TIMEOUT 600
  )
  if(CV_DEPENDS)
    set_tests_properties(${CV_NAME} PROPERTIES
      DEPENDS "${CV_DEPENDS}"
    )
  endif()
  _mbt_link_deps(${CV_NAME} "${CV_DEPENDS}")
endmacro()

# --- FV-FV order 1 vs order 2: higher order should have lower error ---
add_convergence_test(NAME mbtempest_conv_fv_o1_vs_o2
  COARSE_ARGS "-t;5;-l;ne30.h5m;-l;rll90.h5m;-w;-m;fv;-m;fv;-o;1;-o;1;--verify;--var;SH;-f;conv_fv_o1.nc"
  FINE_ARGS   "-t;5;-l;ne30.h5m;-l;rll90.h5m;-w;-m;fv;-m;fv;-o;2;-o;2;--verify;--var;SH;-f;conv_fv_o2.nc"
  LABELS "mbtempest_remap")

# --- FV-FV: order 2 vs order 3 (monotonic improvement with order) ---
add_convergence_test(NAME mbtempest_conv_fv_o2_vs_o3
  COARSE_ARGS "-t;5;-l;ne30.h5m;-l;icod30.h5m;-w;-m;fv;-m;fv;-o;2;-o;2;--verify;--var;SH;-f;conv_fv_icod30_o2.nc"
  FINE_ARGS   "-t;5;-l;ne30.h5m;-l;icod30.h5m;-w;-m;fv;-m;fv;-o;3;-o;3;--verify;--var;SH;-f;conv_fv_icod30_o3.nc"
  LABELS "mbtempest_remap")

# --- CGLL-FV order 2 vs order 4: higher order should have lower error ---
add_convergence_test(NAME mbtempest_conv_cgll_o2_vs_o4
  COARSE_ARGS "-t;5;-l;ne30_se_o2.h5m;-l;rll90.h5m;-w;-m;cgll;-m;fv;-o;2;-o;1;-g;GLOBAL_DOFS;-g;GLOBAL_ID;--verify;--var;SV;-f;conv_cgll_o2.nc"
  FINE_ARGS   "-t;5;-l;ne30_se_o4.h5m;-l;rll90.h5m;-w;-m;cgll;-m;fv;-o;4;-o;1;-g;GLOBAL_DOFS;-g;GLOBAL_ID;--verify;--var;SV;-f;conv_cgll_o4.nc"
  LABELS "mbtempest_remap;mbtempest_se"
  DEPENDS "mbtempest_se_convert_cs30_o2;mbtempest_se_convert_cs30_o4")

# There is deliberately no CGLL-FV vs CGLL-CGLL comparison here. The two runs project onto
# different targets (rll90 at order 1 against ne25_se_o4 at order 4), so the L_inf errors are
# measured at different points of different meshes and neither ordering of them says anything
# about accuracy. The other convergence cases hold the target fixed and vary only the order.

# ==============================================================================
# Category 11: Bit-for-bit parity with native TempestRemap (opt-in)
# ==============================================================================
#
# The sanity check on the serial algorithms: mbtempest computes the overlap, writes it in
# TempestRemap's Exodus layout (-i <file>.g), and GenerateOfflineMap is run on THAT overlap with
# the same source/target .g meshes, so the two kernels see identical inputs; the maps are then
# compared at tolerance 0 -- weights and area_a/area_b (-A). frac and the coordinate arrays are
# not compared: native writes exact grid coordinates for rectilinear meshes and keeps the
# degenerate pole quads mbtempest stores as triangles.
#
# This is only meaningful when GenerateOfflineMap and libMOAB were produced by the same
# compiler at the same optimisation level and with the same floating-point flags: in
# particular MOAB_STRICT_FP_TRAPS must be OFF (its -ftrapping-math suppresses FMA contraction
# in some loops and moves ~20% of the weights by an ulp). Hence off by default.
#
# Mesh pairs are chosen so the overlap has no node pairs closer than TempestRemap's node-merge
# tolerance (1e-12): its reader merges such nodes, which changes a few polygons and would make
# the comparison a test of the reader rather than of the kernels. ne30->rll90 has 256 such
# pairs at the cube corners and is deliberately absent; rll90->ne25 and ne30->ne25 have none.
option(MOAB_MBTEMPEST_NATIVE_PARITY
  "Compare mbtempest maps bit-for-bit against GenerateOfflineMap on the same overlap" OFF)
if(MOAB_MBTEMPEST_NATIVE_PARITY)
  find_program(TEMPESTREMAP_GENERATEOFFLINEMAP GenerateOfflineMap
    HINTS ${TEMPESTREMAP_DIR}/bin ${TEMPESTREMAP_DIR}/../bin
    DOC "TempestRemap's GenerateOfflineMap, built with the same compiler and FP flags as MOAB")
  if(NOT TEMPESTREMAP_GENERATEOFFLINEMAP)
    message(WARNING "MOAB_MBTEMPEST_NATIVE_PARITY is ON but GenerateOfflineMap was not found under "
                    "${TEMPESTREMAP_DIR}/bin; set TEMPESTREMAP_GENERATEOFFLINEMAP. No parity tests registered.")
  endif()
  if(MOAB_STRICT_FP_TRAPS)
    message(WARNING "MOAB_MBTEMPEST_NATIVE_PARITY with MOAB_STRICT_FP_TRAPS=ON: the parity tests will "
                    "fail by an ulp in some weights (-ftrapping-math changes the FP code generation).")
  endif()
endif()

# native GenerateOfflineMap reads Exodus; rll90.g is the same grid mbtempest -t 1 writes to h5m
if(MOAB_MBTEMPEST_NATIVE_PARITY AND TEMPESTREMAP_GENERATEOFFLINEMAP)
  add_mbtempest_test(NAME mbtempest_parity_gen_rll90_g NORECORD
    ARGS -t 1 -r 90 -f rll90.g
    LABELS "mbtempest_gen;mbtempest_parity")
endif()

# add_native_parity_case(CASE <name> SOURCE <mesh.h5m> SOURCE_G <mesh.g> TARGET <mesh.h5m>
#   TARGET_G <mesh.g> IN_TYPE <fv|cgll|dgll> IN_NP <n> OUT_TYPE <..> OUT_NP <n>
#   [ARGS <extra mbtempest args>] [DEPENDS <tests>] [LABELS <labels>])
macro(add_native_parity_case)
  cmake_parse_arguments(NP "" "CASE;SOURCE;SOURCE_G;TARGET;TARGET_G;IN_TYPE;IN_NP;OUT_TYPE;OUT_NP" "ARGS;DEPENDS;LABELS" ${ARGN})
  if(MOAB_MBTEMPEST_NATIVE_PARITY AND TEMPESTREMAP_GENERATEOFFLINEMAP)
    set(_np_ov  ov_parity_${NP_CASE}.g)
    set(_np_mb  map_parity_mb_${NP_CASE}.nc)
    set(_np_nat map_parity_native_${NP_CASE}.nc)
    add_mbtempest_test(NAME mbtempest_parity_mb_${NP_CASE} NORECORD
      ARGS -t 5 -l ${NP_SOURCE} -l ${NP_TARGET} -i ${_np_ov} -w
           -m ${NP_IN_TYPE} -m ${NP_OUT_TYPE} -o ${NP_IN_NP} -o ${NP_OUT_NP} ${NP_ARGS} -f ${_np_mb}
      LABELS "mbtempest_parity;${NP_LABELS}"
      DEPENDS "${NP_DEPENDS}")
    _mbt_claim_output(mbtempest_parity_mb_${NP_CASE} ${_np_ov})
    add_test(NAME mbtempest_parity_native_${NP_CASE}
      COMMAND ${TEMPESTREMAP_GENERATEOFFLINEMAP} --in_mesh ${NP_SOURCE_G} --out_mesh ${NP_TARGET_G}
              --ov_mesh ${_np_ov} --in_type ${NP_IN_TYPE} --in_np ${NP_IN_NP}
              --out_type ${NP_OUT_TYPE} --out_np ${NP_OUT_NP} --out_map ${_np_nat}
      WORKING_DIRECTORY ${MBTEMPEST_TEST_DIR})
    set_tests_properties(mbtempest_parity_native_${NP_CASE} PROPERTIES
      LABELS "mbtempest;mbtempest_parity;${NP_LABELS}" TIMEOUT 600
      DEPENDS "mbtempest_parity_mb_${NP_CASE}")
    _mbt_link_deps(mbtempest_parity_native_${NP_CASE} "mbtempest_parity_mb_${NP_CASE}")
    _mbt_claim_output(mbtempest_parity_native_${NP_CASE} ${_np_nat})
    add_test(NAME mbtempest_parity_compare_${NP_CASE}
      COMMAND ${MBCMPMAPS_EXE} -i ${MBTEMPEST_TEST_DIR}/${_np_nat} -j ${MBTEMPEST_TEST_DIR}/${_np_mb} -t 0.0 -A
      WORKING_DIRECTORY ${MBTEMPEST_TEST_DIR})
    set_tests_properties(mbtempest_parity_compare_${NP_CASE} PROPERTIES
      LABELS "mbtempest;mbtempest_parity;mbtempest_verify;${NP_LABELS}" TIMEOUT 120
      DEPENDS "mbtempest_parity_native_${NP_CASE}")
    _mbt_link_deps(mbtempest_parity_compare_${NP_CASE} "mbtempest_parity_native_${NP_CASE}")
  endif()
endmacro()

set(_np_se "mbtempest_se_convert_cs30_o4;mbtempest_se_convert_cs25_o4")
set(_np_se2 "mbtempest_se_convert_cs30_o2;mbtempest_se_convert_cs25_o2")
# SE -> SE, both orders, all four continuity pairings
add_native_parity_case(CASE cgll_cgll_o4_o4 SOURCE ne30_se_o4.h5m SOURCE_G ne30_se.g TARGET ne25_se_o4.h5m TARGET_G ne25_se.g
  IN_TYPE cgll IN_NP 4 OUT_TYPE cgll OUT_NP 4 ARGS -g GLOBAL_DOFS -g GLOBAL_DOFS DEPENDS ${_np_se} LABELS "mbtempest_se")
add_native_parity_case(CASE dgll_dgll_o4_o4 SOURCE ne30_se_o4.h5m SOURCE_G ne30_se.g TARGET ne25_se_o4.h5m TARGET_G ne25_se.g
  IN_TYPE dgll IN_NP 4 OUT_TYPE dgll OUT_NP 4 ARGS -g DGLOBAL_DOFS -g DGLOBAL_DOFS DEPENDS ${_np_se} LABELS "mbtempest_se;mbtempest_dgll")
add_native_parity_case(CASE dgll_cgll_o4_o4 SOURCE ne30_se_o4.h5m SOURCE_G ne30_se.g TARGET ne25_se_o4.h5m TARGET_G ne25_se.g
  IN_TYPE dgll IN_NP 4 OUT_TYPE cgll OUT_NP 4 ARGS -g DGLOBAL_DOFS -g GLOBAL_DOFS DEPENDS ${_np_se} LABELS "mbtempest_se;mbtempest_dgll")
add_native_parity_case(CASE cgll_dgll_o4_o4 SOURCE ne30_se_o4.h5m SOURCE_G ne30_se.g TARGET ne25_se_o4.h5m TARGET_G ne25_se.g
  IN_TYPE cgll IN_NP 4 OUT_TYPE dgll OUT_NP 4 ARGS -g GLOBAL_DOFS -g DGLOBAL_DOFS DEPENDS ${_np_se} LABELS "mbtempest_se;mbtempest_dgll")
add_native_parity_case(CASE cgll_cgll_o2_o2 SOURCE ne30_se_o2.h5m SOURCE_G ne30_se.g TARGET ne25_se_o2.h5m TARGET_G ne25_se.g
  IN_TYPE cgll IN_NP 2 OUT_TYPE cgll OUT_NP 2 ARGS -g GLOBAL_DOFS -g GLOBAL_DOFS DEPENDS ${_np_se2} LABELS "mbtempest_se")
add_native_parity_case(CASE dgll_dgll_o2_o2 SOURCE ne30_se_o2.h5m SOURCE_G ne30_se.g TARGET ne25_se_o2.h5m TARGET_G ne25_se.g
  IN_TYPE dgll IN_NP 2 OUT_TYPE dgll OUT_NP 2 ARGS -g DGLOBAL_DOFS -g DGLOBAL_DOFS DEPENDS ${_np_se2} LABELS "mbtempest_se;mbtempest_dgll")
# SE -> FV and FV -> SE
add_native_parity_case(CASE cgll_fv_o4_o1 SOURCE ne30_se_o4.h5m SOURCE_G ne30_se.g TARGET ne25_se_o4.h5m TARGET_G ne25_se.g
  IN_TYPE cgll IN_NP 4 OUT_TYPE fv OUT_NP 1 ARGS -g GLOBAL_DOFS -g GLOBAL_ID DEPENDS ${_np_se} LABELS "mbtempest_se")
add_native_parity_case(CASE dgll_fv_o4_o1 SOURCE ne30_se_o4.h5m SOURCE_G ne30_se.g TARGET ne25_se_o4.h5m TARGET_G ne25_se.g
  IN_TYPE dgll IN_NP 4 OUT_TYPE fv OUT_NP 1 ARGS -g DGLOBAL_DOFS -g GLOBAL_ID DEPENDS ${_np_se} LABELS "mbtempest_se;mbtempest_dgll")
add_native_parity_case(CASE fv_cgll_o1_o4 SOURCE rll90.h5m SOURCE_G rll90.g TARGET ne25_se_o4.h5m TARGET_G ne25_se.g
  IN_TYPE fv IN_NP 1 OUT_TYPE cgll OUT_NP 4 ARGS -g GLOBAL_ID -g GLOBAL_DOFS
  DEPENDS "mbtempest_parity_gen_rll90_g;mbtempest_se_convert_cs25_o4" LABELS "mbtempest_se")
add_native_parity_case(CASE fv_dgll_o1_o4 SOURCE rll90.h5m SOURCE_G rll90.g TARGET ne25_se_o4.h5m TARGET_G ne25_se.g
  IN_TYPE fv IN_NP 1 OUT_TYPE dgll OUT_NP 4 ARGS -g GLOBAL_ID -g DGLOBAL_DOFS
  DEPENDS "mbtempest_parity_gen_rll90_g;mbtempest_se_convert_cs25_o4" LABELS "mbtempest_se;mbtempest_dgll")
# FV -> FV at orders 1-3 (the FV meshes are the SE element meshes, used as finite volumes)
foreach(_np_o 1 2 3)
  add_native_parity_case(CASE fv_fv_o${_np_o} SOURCE ne30_se_o4.h5m SOURCE_G ne30_se.g TARGET ne25_se_o4.h5m TARGET_G ne25_se.g
    IN_TYPE fv IN_NP ${_np_o} OUT_TYPE fv OUT_NP ${_np_o} DEPENDS ${_np_se})
endforeach()
add_native_parity_case(CASE fv_fv_o1_rll SOURCE rll90.h5m SOURCE_G rll90.g TARGET ne25_se_o4.h5m TARGET_G ne25_se.g
  IN_TYPE fv IN_NP 1 OUT_TYPE fv OUT_NP 1 DEPENDS "mbtempest_parity_gen_rll90_g;mbtempest_se_convert_cs25_o4")

# ==============================================================================
# Build-system-independent manifest
# ==============================================================================
#
# Everything registered above, as a flat ordered list, written into the build tree. Read it to
# see what the suite does without reading this file, or to drive the same steps from another
# harness; it describes this configuration only (see the note at _mbt_record above).
#
# Not recorded: the convergence tests (they assert an error ratio, not bit-for-bit equality,
# and run through a CMake script) and the native-parity category (off by default and needs a
# GenerateOfflineMap built with matching flags).
# Baseline-generation mode replaces every gold comparison with a copy, so the manifest it
# would produce is not the suite -- write nothing rather than let an incomplete one be adopted.
if(MOAB_MBTEMPEST_GENERATE_BASELINES)
  message(STATUS "mbtempest regression: baseline-generation mode, suite manifest not written")
  return()
endif()

get_property(_mbt_manifest GLOBAL PROPERTY MBT_MANIFEST)
list(JOIN _mbt_manifest "\n" _mbt_manifest_text)
set(_mbt_manifest_header
"# mbtempest regression suite, generated by test/mbtempest_regression/CMakeLists.txt.
# Do not edit: regenerate by configuring with CMake and copying from the build tree.
# MESH|name|mbtempest args              (skipped when the -f output already exists)
# CONVERT|name|mbconvert args
# SERIAL|name|mbtempest args
# MPI|name|nprocs|mbtempest args
# PART|name|nprocs|target|source|out_target|out_inferred
# CMPMAP|name|tol|check_fields|reltol|map1|map2  (map under @BASELINE@/ is skipped when absent)
# CMPFILE|name|extra flags|file1|file2
# CMPMAP tol is used as given; a test that cannot be bitwise opts in to 1e-12 via RELAXED.
# reltol, when set, bounds ||W1-W2||/||W1|| instead; the gold comparisons use it (tol -1) so the
# bound does not tighten per weight as the map grows. It precedes the paths because map2 is read
# as the rest of the line.")
file(WRITE ${CMAKE_CURRENT_BINARY_DIR}/mbtempest_suite.manifest
     "${_mbt_manifest_header}\n${_mbt_manifest_text}\n")
list(LENGTH _mbt_manifest _mbt_manifest_n)
message(STATUS "mbtempest regression: ${_mbt_manifest_n} steps in mbtempest_suite.manifest")

# The autotools build has no CTest, so it replays the manifest instead (run_mbtempest_tests.sh)
# and therefore needs it in the source tree, where the copy is committed. Regenerating it here
# and comparing is what keeps the two build systems running the same matrix: add a case under
# CMake without refreshing the committed copy and this test says so. To adopt a change:
#
#   cp ${CMAKE_CURRENT_BINARY_DIR}/mbtempest_suite.manifest ${CMAKE_CURRENT_SOURCE_DIR}
#
# The comparison is meaningful only in the default configuration -- the manifest is written at
# all only outside baseline-generation mode, and the opt-in native-parity category is excluded
# from it by NORECORD.
add_test(NAME mbtempest_manifest_in_sync
  COMMAND ${CMAKE_COMMAND} -E compare_files
          ${CMAKE_CURRENT_SOURCE_DIR}/mbtempest_suite.manifest
          ${CMAKE_CURRENT_BINARY_DIR}/mbtempest_suite.manifest)
set_tests_properties(mbtempest_manifest_in_sync PROPERTIES
  LABELS "mbtempest;mbtempest_verify" TIMEOUT 60)

# ==============================================================================
# Summary
# ==============================================================================
#
# Test count breakdown:
#   Mesh generation:          10 tests
#   FV-FV serial remap:        7 tests + 7 gold comparisons
#   FV-FV parallel remap:     ~8 tests + ~5 serial-vs-parallel comparisons
#   SE-FV serial + parallel:   8 tests + 4 gold + 4 serial-vs-parallel
#   FV-SE serial only:         2 tests + 2 gold
#   SE-SE serial only:         4 tests + 4 gold
#   FV sub-methods:            4 tests + 4 gold
#   Monotonicity:              4 tests + 4 gold
#   CAAS limiter:              4 tests + 4 gold
#   Advanced options:          7 tests + 7 gold
#   Convergence:               3 additional tests + 1 gold
#   -----------------------------------------------
#   Total:                    ~95 test targets
#
