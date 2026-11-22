# ==============================================================================
# Regression tests for the command-line tools: mbconvert and mbpart
# ==============================================================================
#
# Each case runs a tool on a small committed mesh and compares a canonical digest of what it
# wrote (mesh_digest: counts, every element with its vertex coordinates and tags, the
# conventional sets -- independent of storage order and handles, %.17g coordinates) against a
# gold in golds/<case>.digest. The workflow cases are the exact invocations the mbtempest
# regression suite relies on (mbconvert -B for spectral-element DoFs, mbpart with --inferred),
# on meshes small enough to review a gold by eye.
#
# Two gold-free checks ride along where they apply:
#   SAME_AS  the output describes the same mesh as the input (lossless conversions; a
#            partitioner must not alter the mesh it partitions)
#   PARTS n  the output is a valid n-part partition: n non-empty parts, each element in one
#
# Refreshing golds after an intended change:  MOAB_UPDATE_GOLDS=1 ctest -L tool_regression
# (or MOAB_UPDATE_GOLDS=1 make toolcheck under autotools), then review
# `git diff test/tool_regression/golds` before committing.
#
# Inputs: MeshFiles/unittest, plus inputs/ (cs4_se.g, cs6.h5m, rll12.h5m) written once by
# mbtempest -t 0 -r 4, -t 0 -r 6 and -t 1 -r 12. They are committed rather than generated so a
# gold here cannot move because mbtempest or TempestRemap changed.
#
# Both build systems run the same cases: every add_tool_case below is also recorded in
# tool_suite.manifest -- whether or not this configuration can run it, so the manifest does not
# depend on the configuration -- and run_tool_tests.sh replays that under autotools.

add_executable( mesh_digest mesh_digest.cpp )
set_target_properties( mesh_digest PROPERTIES COMPILE_FLAGS "${MOAB_DEFINES}" )
target_link_libraries( mesh_digest MOAB )

set( TOOLREG_WORK   "${CMAKE_CURRENT_BINARY_DIR}/work" )
set( TOOLREG_GOLDS  "${CMAKE_CURRENT_SOURCE_DIR}/golds" )
set( TOOLREG_INPUTS "${CMAKE_CURRENT_SOURCE_DIR}/inputs" )
set( TOOLREG_UNIT   "${MOAB_ABSSRC_DIR}/MeshFiles/unittest" )

# What this configuration can run. The tool itself is always a requirement.
set( _toolreg_have_mbconvert FALSE )
set( _toolreg_have_mbpart FALSE )
set( _toolreg_have_zoltan ${MOAB_HAVE_ZOLTAN} )
set( _toolreg_have_netcdf FALSE )
set( _toolreg_have_tempestremap FALSE )
if( TARGET mbconvert )
  set( _toolreg_have_mbconvert TRUE )
endif()
if( TARGET mbpart )
  set( _toolreg_have_mbpart TRUE )
endif()
if( MOAB_HAVE_NETCDF )
  set( _toolreg_have_netcdf TRUE )
endif()
if( MOAB_HAVE_TEMPESTREMAP )
  set( _toolreg_have_tempestremap TRUE )
endif()

# Paths in the manifest are written relative to two roots, so it is the same in every tree.
function( _toolreg_portable out )
  set( _s "${ARGN}" )
  string( REPLACE "${TOOLREG_INPUTS}" "@INPUTS@" _s "${_s}" )
  string( REPLACE "${TOOLREG_UNIT}" "@UNIT@" _s "${_s}" )
  string( REPLACE ";" " " _s "${_s}" )
  set( ${out} "${_s}" PARENT_SCOPE )
endfunction()

# add_tool_case(NAME <case> TOOL mbconvert|mbpart [REQUIRES netcdf tempestremap ...]
#               ARGS <args...> OUTPUTS <files...> [DIGEST_ARGS ...]
#               [SAME_AS <mesh>] [SAME_AS_ARGS ...] [PARTS <n>])
# Golds are golds/<case>.digest for a single output, golds/<case>.<k>.digest for several.
function( add_tool_case )
  cmake_parse_arguments( TC "" "NAME;TOOL;SAME_AS;PARTS" "REQUIRES;ARGS;OUTPUTS;DIGEST_ARGS;SAME_AS_ARGS" ${ARGN} )
  set( _req ${TC_TOOL} ${TC_REQUIRES} )

  # --- the manifest record, unconditionally ------------------------------------------------
  _toolreg_portable( _m_req ${_req} )
  string( REPLACE " " "," _m_req "${_m_req}" )
  _toolreg_portable( _m_args ${TC_ARGS} )
  _toolreg_portable( _m_outs ${TC_OUTPUTS} )
  _toolreg_portable( _m_dargs ${TC_DIGEST_ARGS} )
  _toolreg_portable( _m_same ${TC_SAME_AS} )
  _toolreg_portable( _m_sargs ${TC_SAME_AS_ARGS} )
  set_property( GLOBAL APPEND PROPERTY TOOLREG_MANIFEST
                "CASE|${TC_NAME}|${_m_req}|${TC_TOOL}|${_m_args}|${_m_outs}|${_m_dargs}|${_m_same}|${_m_sargs}|${TC_PARTS}" )

  # --- the ctest, when this configuration can run it ---------------------------------------
  foreach( _r ${_req} )
    if( NOT _toolreg_have_${_r} )
      return()
    endif()
  endforeach()
  list( LENGTH TC_OUTPUTS _n )
  set( _golds "" )
  if( _n EQUAL 1 )
    list( APPEND _golds "${TOOLREG_GOLDS}/${TC_NAME}.digest" )
  else()
    math( EXPR _last "${_n} - 1" )
    foreach( _k RANGE ${_last} )
      math( EXPR _k1 "${_k} + 1" )
      list( APPEND _golds "${TOOLREG_GOLDS}/${TC_NAME}.${_k1}.digest" )
    endforeach()
  endif()
  # Lists reach the script intact inside one quoted argument each ("-DCOMMAND=a;b;c"): the
  # generated add_test quotes it, and -D keeps the ';'. Escaping them would deliver '\;'.
  set( _cmd "$<TARGET_FILE:${TC_TOOL}>;${TC_ARGS}" )
  set( _extra "" )
  if( TC_SAME_AS )
    list( APPEND _extra "-DSAME_AS=${TC_SAME_AS}" )
    if( TC_SAME_AS_ARGS )
      string( REPLACE ";" "\\;" _sargs "${TC_SAME_AS_ARGS}" )  # inside a list: one level down
      list( APPEND _extra "-DSAME_AS_ARGS=${_sargs}" )
    endif()
  endif()
  if( TC_PARTS )
    list( APPEND _extra "-DPARTS=${TC_PARTS}" )
  endif()
  add_test( NAME ${TC_NAME}
            COMMAND ${CMAKE_COMMAND} -DNAME=${TC_NAME} -DWORKDIR=${TOOLREG_WORK}/${TC_NAME}
                    -DDIGEST=$<TARGET_FILE:mesh_digest> "-DCOMMAND=${_cmd}" "-DOUTPUTS=${TC_OUTPUTS}"
                    "-DGOLDS=${_golds}" "-DDIGEST_ARGS=${TC_DIGEST_ARGS}" ${_extra}
                    -P ${CMAKE_CURRENT_SOURCE_DIR}/run_tool_case.cmake )
  set_tests_properties( ${TC_NAME} PROPERTIES LABELS "tool_regression;${TC_TOOL}" TIMEOUT 120 )
endfunction()

# ------------------------------------------------------------------------------
# mbconvert: format conversions
# ------------------------------------------------------------------------------

# Lossless: the MOAB native format keeps everything.
# Reading an ExodusII (.g) mesh needs NetCDF, as writing one does.
add_tool_case( NAME mbconvert_exodus_to_h5m TOOL mbconvert REQUIRES netcdf
               ARGS ${TOOLREG_UNIT}/125hex.g out.h5m OUTPUTS out.h5m
               SAME_AS ${TOOLREG_UNIT}/125hex.g )
add_tool_case( NAME mbconvert_vtk_to_h5m TOOL mbconvert
               ARGS ${TOOLREG_UNIT}/mbtest1.vtk out.h5m OUTPUTS out.h5m
               SAME_AS ${TOOLREG_UNIT}/mbtest1.vtk )

# VTK writes coordinates with 10 significant digits by default: the gold records the rounding.
add_tool_case( NAME mbconvert_exodus_to_vtk TOOL mbconvert REQUIRES netcdf
               ARGS ${TOOLREG_UNIT}/125hex.g out.vtk OUTPUTS out.vtk )
add_tool_case( NAME mbconvert_vtk_to_vtk TOOL mbconvert
               ARGS ${TOOLREG_UNIT}/sphere_quads_5.vtk out.vtk OUTPUTS out.vtk )
# ... and all 17 with PRECISION=17, which must then be lossless.
add_tool_case( NAME mbconvert_vtk_to_vtk_precision17 TOOL mbconvert
               ARGS -o PRECISION=17 ${TOOLREG_UNIT}/sphere_quads_5.vtk out.vtk OUTPUTS out.vtk
               SAME_AS ${TOOLREG_UNIT}/sphere_quads_5.vtk )

# Exodus keeps only the elements in blocks and numbers every element it writes.
add_tool_case( NAME mbconvert_exodus_to_exodus TOOL mbconvert REQUIRES netcdf
               ARGS ${TOOLREG_UNIT}/8hex.g out.exo OUTPUTS out.exo
               SAME_AS ${TOOLREG_UNIT}/8hex.g )
add_tool_case( NAME mbconvert_vtk_to_exodus TOOL mbconvert REQUIRES netcdf
               ARGS ${TOOLREG_UNIT}/sphere_quads_5.vtk out.exo OUTPUTS out.exo
               DIGEST_ARGS --key coordinates --ignore-tags GLOBAL_ID
               SAME_AS ${TOOLREG_UNIT}/sphere_quads_5.vtk
               SAME_AS_ARGS --sections counts,elements --key coordinates --ignore-tags GLOBAL_ID )
# mixed element types: one block per type, since an Exodus block holds a single type
add_tool_case( NAME mbconvert_mixed_vtk_to_exodus TOOL mbconvert REQUIRES netcdf
               ARGS ${TOOLREG_UNIT}/mbtest1.vtk out.exo OUTPUTS out.exo
               DIGEST_ARGS --key coordinates --ignore-tags GLOBAL_ID )

# The mbtempest workflow: TempestRemap reader, continuous and discontinuous GLL DoF tags.
foreach( _np 2 4 )
  add_tool_case( NAME mbconvert_tempest_se_o${_np} TOOL mbconvert REQUIRES tempestremap netcdf
                 ARGS -B ${TOOLREG_INPUTS}/cs4_se.g out.h5m -i GLOBAL_DOFS -r ${_np}
                 OUTPUTS out.h5m )
endforeach()

# ------------------------------------------------------------------------------
# mbpart: RCB and inferred partitions require Zoltan.
# ------------------------------------------------------------------------------
# A partitioner must not alter the mesh it partitions: counts and elements are compared
# with the input, the part sets with the gold.
set( _geom --sections counts,elements )

add_tool_case( NAME mbpart_rcb_sphere_4 TOOL mbpart REQUIRES zoltan
               ARGS 4 -z RCB ${TOOLREG_INPUTS}/cs6.h5m out.h5m OUTPUTS out.h5m
               PARTS 4 SAME_AS ${TOOLREG_INPUTS}/cs6.h5m SAME_AS_ARGS ${_geom} )
add_tool_case( NAME mbpart_rcb_hex_5 TOOL mbpart REQUIRES zoltan netcdf
               ARGS 5 -z RCB ${TOOLREG_UNIT}/125hex.g out.h5m OUTPUTS out.h5m
               PARTS 5 SAME_AS ${TOOLREG_UNIT}/125hex.g SAME_AS_ARGS ${_geom} )

# The mbtempest workflow (run_partition.cmake): partition the target, infer the source
# partition from it, both on the sphere.
add_tool_case( NAME mbpart_inferred_sphere_3 TOOL mbpart REQUIRES zoltan
               ARGS 3 -z RCB ${TOOLREG_INPUTS}/rll12.h5m target.h5m
                    --inferred ${TOOLREG_INPUTS}/cs6.h5m --inferred_output source.h5m
                    --project_on_sphere 2 --recompute_rcb_box
               OUTPUTS target.h5m source.h5m PARTS 3 )

moab_banner_matching( io "^mbconvert_" )
moab_banner_matching( core "^mbpart_" )

# ------------------------------------------------------------------------------
# The manifest, for the autotools replay (run_tool_tests.sh)
# ------------------------------------------------------------------------------
# The autotools build has no CTest, so it replays the committed copy in the source tree;
# regenerating it here and comparing keeps the two build systems on the same cases. To adopt
# a change:  cp <build>/test/tool_regression/tool_suite.manifest test/tool_regression/
get_property( _toolreg_manifest GLOBAL PROPERTY TOOLREG_MANIFEST )
list( JOIN _toolreg_manifest "\n" _toolreg_text )
file( WRITE ${CMAKE_CURRENT_BINARY_DIR}/tool_suite.manifest
"# Tool regression cases, generated by test/tool_regression/CMakeLists.txt.
# Do not edit: regenerate by configuring with CMake and copying from the build tree.
# CASE|name|requires|tool|args|outputs|digest args|same-as mesh|same-as digest args|parts
#   requires: comma-separated, from mbconvert, mbpart, netcdf, tempestremap, zoltan
#   lists are space-separated; @UNIT@ = MeshFiles/unittest, @INPUTS@ = test/tool_regression/inputs
${_toolreg_text}
" )
add_test( NAME tool_regression_manifest_in_sync
          COMMAND ${CMAKE_COMMAND} -E compare_files ${CMAKE_CURRENT_SOURCE_DIR}/tool_suite.manifest
                  ${CMAKE_CURRENT_BINARY_DIR}/tool_suite.manifest )
set_tests_properties( tool_regression_manifest_in_sync PROPERTIES LABELS "tool_regression" TIMEOUT 60 )
moab_banner_tests( general tool_regression_manifest_in_sync )
