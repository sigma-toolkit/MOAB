set( LIBS MOAB ${LAPACK_LIBRARIES} ${BLAS_LIBRARIES} )
set( TESTS point_location.cpp
           tree_searching_perf.cpp
           sploc_searching_perf.cpp )

foreach( fname ${TESTS} )
  string( REPLACE ".cpp" "" tmp ${fname} )
  string( REPLACE ".cc" "" base ${tmp} )
  add_executable( ${base} ${CMAKE_SOURCE_DIR}/test/TestUtil.hpp ${fname})
  set_target_properties( ${base} PROPERTIES COMPILE_FLAGS "${MOAB_DEFINES} -DIS_BUILDING_MB" )
  target_link_libraries( ${base} ${LIBS} )
endforeach()

# Needs libmbcoupler (only built with MPI), as in Makefile.am
if ( TARGET mbcoupler )
  add_executable( elem_eval_time ${CMAKE_SOURCE_DIR}/test/TestUtil.hpp elem_eval_time.cpp )
  set_target_properties( elem_eval_time PROPERTIES COMPILE_FLAGS "${MOAB_DEFINES} -DIS_BUILDING_MB" )
  target_include_directories( elem_eval_time PRIVATE ${CMAKE_SOURCE_DIR}/tools/mbcoupler )
  target_link_libraries( elem_eval_time mbcoupler ${LIBS} )
endif ( )
