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
# then review `git diff test/tool_regression/golds` before committing.
#
# Inputs: MeshFiles/unittest, plus inputs/ (cs4_se.g, cs6.h5m, rll12.h5m) written once by
# mbtempest -t 0 -r 4, -t 0 -r 6 and -t 1 -r 12. They are committed rather than generated so a
# gold here cannot move because mbtempest or TempestRemap changed.

add_executable( mesh_digest mesh_digest.cpp )
set_target_properties( mesh_digest PROPERTIES COMPILE_FLAGS "${MOAB_DEFINES}" )
target_link_libraries( mesh_digest MOAB )

set( TOOLREG_WORK   "${CMAKE_CURRENT_BINARY_DIR}/work" )
set( TOOLREG_GOLDS  "${CMAKE_CURRENT_SOURCE_DIR}/golds" )
set( TOOLREG_INPUTS "${CMAKE_CURRENT_SOURCE_DIR}/inputs" )
set( TOOLREG_UNIT   "${MOAB_ABSSRC_DIR}/MeshFiles/unittest" )

# add_tool_case(NAME <case> LABEL mbconvert|mbpart COMMAND <tool> <args...>
#               OUTPUTS <files...> [DIGEST_ARGS ...] [SAME_AS <mesh>] [SAME_AS_ARGS ...]
#               [PARTS <n>])
# Golds are golds/<case>.digest for a single output, golds/<case>.<k>.digest for several.
function( add_tool_case )
  cmake_parse_arguments( TC "" "NAME;LABEL;SAME_AS;PARTS" "COMMAND;OUTPUTS;DIGEST_ARGS;SAME_AS_ARGS" ${ARGN} )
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
  set( _cmd "${TC_COMMAND}" )
  set( _outs "${TC_OUTPUTS}" )
  set( _dargs "${TC_DIGEST_ARGS}" )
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
                    -DDIGEST=$<TARGET_FILE:mesh_digest> "-DCOMMAND=${_cmd}" "-DOUTPUTS=${_outs}"
                    "-DGOLDS=${_golds}" "-DDIGEST_ARGS=${_dargs}" ${_extra}
                    -P ${CMAKE_CURRENT_SOURCE_DIR}/run_tool_case.cmake )
  set_tests_properties( ${TC_NAME} PROPERTIES LABELS "tool_regression;${TC_LABEL}" TIMEOUT 120 )
endfunction()

# ------------------------------------------------------------------------------
# mbconvert: format conversions
# ------------------------------------------------------------------------------
if( TARGET mbconvert )
  set( _C $<TARGET_FILE:mbconvert> )

  # Lossless: the MOAB native format keeps everything.
  add_tool_case( NAME mbconvert_exodus_to_h5m LABEL mbconvert
                 COMMAND ${_C} ${TOOLREG_UNIT}/125hex.g out.h5m OUTPUTS out.h5m
                 SAME_AS ${TOOLREG_UNIT}/125hex.g )
  add_tool_case( NAME mbconvert_vtk_to_h5m LABEL mbconvert
                 COMMAND ${_C} ${TOOLREG_UNIT}/mbtest1.vtk out.h5m OUTPUTS out.h5m
                 SAME_AS ${TOOLREG_UNIT}/mbtest1.vtk )

  # VTK writes coordinates with 10 significant digits by default: the gold records the rounding.
  add_tool_case( NAME mbconvert_exodus_to_vtk LABEL mbconvert
                 COMMAND ${_C} ${TOOLREG_UNIT}/125hex.g out.vtk OUTPUTS out.vtk )
  add_tool_case( NAME mbconvert_vtk_to_vtk LABEL mbconvert
                 COMMAND ${_C} ${TOOLREG_UNIT}/sphere_quads_5.vtk out.vtk OUTPUTS out.vtk )
  # ... and all 17 with PRECISION=17, which must then be lossless.
  add_tool_case( NAME mbconvert_vtk_to_vtk_precision17 LABEL mbconvert
                 COMMAND ${_C} -o PRECISION=17 ${TOOLREG_UNIT}/sphere_quads_5.vtk out.vtk OUTPUTS out.vtk
                 SAME_AS ${TOOLREG_UNIT}/sphere_quads_5.vtk )

  if( MOAB_HAVE_NETCDF )
    # Exodus keeps only the elements in blocks and numbers every element it writes.
    add_tool_case( NAME mbconvert_exodus_to_exodus LABEL mbconvert
                   COMMAND ${_C} ${TOOLREG_UNIT}/8hex.g out.exo OUTPUTS out.exo
                   SAME_AS ${TOOLREG_UNIT}/8hex.g )
    add_tool_case( NAME mbconvert_vtk_to_exodus LABEL mbconvert
                   COMMAND ${_C} ${TOOLREG_UNIT}/sphere_quads_5.vtk out.exo OUTPUTS out.exo
                   DIGEST_ARGS --key coordinates --ignore-tags GLOBAL_ID
                   SAME_AS ${TOOLREG_UNIT}/sphere_quads_5.vtk
                   SAME_AS_ARGS --sections counts,elements --key coordinates --ignore-tags GLOBAL_ID )
    # mixed element types: one block per type, since an Exodus block holds a single type
    add_tool_case( NAME mbconvert_mixed_vtk_to_exodus LABEL mbconvert
                   COMMAND ${_C} ${TOOLREG_UNIT}/mbtest1.vtk out.exo OUTPUTS out.exo
                   DIGEST_ARGS --key coordinates --ignore-tags GLOBAL_ID )
  endif()

  # The mbtempest workflow: TempestRemap reader, continuous and discontinuous GLL DoF tags.
  if( MOAB_HAVE_TEMPESTREMAP )
    foreach( _np 2 4 )
      add_tool_case( NAME mbconvert_tempest_se_o${_np} LABEL mbconvert
                     COMMAND ${_C} -B ${TOOLREG_INPUTS}/cs4_se.g out.h5m -i GLOBAL_DOFS -r ${_np}
                     OUTPUTS out.h5m )
    endforeach()
  endif()
endif()

# ------------------------------------------------------------------------------
# mbpart: partitions (serial tool; needs Zoltan or Metis)
# ------------------------------------------------------------------------------
if( TARGET mbpart )
  set( _P $<TARGET_FILE:mbpart> )
  # A partitioner must not alter the mesh it partitions: counts and elements are compared
  # with the input, the part sets with the gold.
  set( _geom --sections counts,elements )

  add_tool_case( NAME mbpart_rcb_sphere_4 LABEL mbpart
                 COMMAND ${_P} 4 -z RCB ${TOOLREG_INPUTS}/cs6.h5m out.h5m OUTPUTS out.h5m
                 PARTS 4 SAME_AS ${TOOLREG_INPUTS}/cs6.h5m SAME_AS_ARGS ${_geom} )
  add_tool_case( NAME mbpart_rcb_hex_5 LABEL mbpart
                 COMMAND ${_P} 5 -z RCB ${TOOLREG_UNIT}/125hex.g out.h5m OUTPUTS out.h5m
                 PARTS 5 SAME_AS ${TOOLREG_UNIT}/125hex.g SAME_AS_ARGS ${_geom} )

  # The mbtempest workflow (run_partition.cmake): partition the target, infer the source
  # partition from it, both on the sphere.
  add_tool_case( NAME mbpart_inferred_sphere_3 LABEL mbpart
                 COMMAND ${_P} 3 -z RCB ${TOOLREG_INPUTS}/rll12.h5m target.h5m
                         --inferred ${TOOLREG_INPUTS}/cs6.h5m --inferred_output source.h5m
                         --project_on_sphere 2 --recompute_rcb_box
                 OUTPUTS target.h5m source.h5m PARTS 3 )
endif()

moab_banner_matching( io "^mbconvert_" )
moab_banner_matching( core "^mbpart_" )
