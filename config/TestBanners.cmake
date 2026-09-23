#
# Top-level CTest banners.
#
# `ctest` prints a "Label Time Summary" at the end of a run. It is only useful if the labels
# partition the suite, so every test carries exactly one banner naming the part of MOAB it
# exercises:
#
#   io           file readers and writers, the HDF5 layer, file options
#   core         the mesh itself: data model, topology, adjacency, tags, sets, geometry,
#                search trees, mesh quality, intersection, parallel mesh infrastructure
#   performance  timing and memory-scaling tests
#   iMOAB        the iMOAB interface and the coupler/remapping workflows driven through it
#   general      everything that is none of the above: other drivers and utility classes
#
# A test that already belongs to a meaningful family of its own keeps that family's label
# instead (the mbtempest regression suite is labelled `mbtempest` and is not given a banner).
#
# Banners are additive: a test keeps whatever finer labels it already has, and a test that
# already carries a banner is never given a second one -- so the summary's banner times add up
# to the suite, and `ctest -L core` selects exactly one part.
#
# Usage, at the END of a directory's CMakeLists.txt (after its tests are registered):
#
#   moab_banner_tests( io h5file_test h5legacy )   # by name
#   moab_banner_matching( iMOAB "^imoab_" )        # by regex, this directory only
#   moab_banner_remaining( core )                  # everything here without a banner yet
#

set( MOAB_TEST_BANNERS io core performance iMOAB general )

# Does this test already carry one of the banners?
function( _moab_test_has_banner tname outvar )
  set( _has FALSE )
  get_test_property( ${tname} LABELS _labels )
  if( _labels )
    foreach( _b ${MOAB_TEST_BANNERS} )
      if( "${_b}" IN_LIST _labels )
        set( _has TRUE )
      endif()
    endforeach()
  endif()
  set( ${outvar} ${_has} PARENT_SCOPE )
endfunction()

# Give the named tests a banner, unless they already have one. Unknown names are ignored, so a
# call may list tests that only exist under some configuration.
function( moab_banner_tests banner )
  if( NOT "${banner}" IN_LIST MOAB_TEST_BANNERS )
    message( FATAL_ERROR "moab_banner_tests: '${banner}' is not one of ${MOAB_TEST_BANNERS}" )
  endif()
  foreach( _t ${ARGN} )
    if( TEST ${_t} )
      _moab_test_has_banner( ${_t} _has )
      if( NOT _has )
        set_property( TEST ${_t} APPEND PROPERTY LABELS ${banner} )
      endif()
    endif()
  endforeach()
endfunction()

# Give every test of the current directory whose name matches `regex` a banner.
function( moab_banner_matching banner regex )
  get_property( _ts DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}" PROPERTY TESTS )
  foreach( _t ${_ts} )
    if( "${_t}" MATCHES "${regex}" )
      moab_banner_tests( ${banner} ${_t} )
    endif()
  endforeach()
endfunction()

# Give every test of the current directory that has no banner yet this one.
function( moab_banner_remaining banner )
  get_property( _ts DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}" PROPERTY TESTS )
  moab_banner_tests( ${banner} ${_ts} )
endfunction()
