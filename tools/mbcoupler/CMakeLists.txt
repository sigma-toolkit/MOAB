include_directories(
    ${CMAKE_CURRENT_SOURCE_DIR}
    ${CMAKE_SOURCE_DIR}/src
    ${CMAKE_SOURCE_DIR}/src/parallel
    ${CMAKE_SOURCE_DIR}/src/moab/point_locater/lotte
    ${CMAKE_SOURCE_DIR}/test
)

set( MBCOUPLER_SRCS Coupler.cpp
                    DataCoupler.cpp
                    ElemUtil.cpp )

set( MBCOUPLER_INCLUDE_SRCS Coupler.hpp
                            DataCoupler.hpp
                            ElemUtil.hpp )

set_source_files_properties( ${MBCOUPLER_SRCS}
  COMPILE_FLAGS "${MOAB_DEFINES} -DIS_BUILDING_MB"
)

add_library( mbcoupler
  ${MBCOUPLER_SRCS}
  ${MBCOUPLER_INCLUDE_SRCS} )

target_link_libraries( mbcoupler MOAB ${LAPACK_LIBRARIES} ${BLAS_LIBRARIES} )
# Same library names as the autotools (libtool) build: libmbcoupler.so.0 and
# libmbcoupler.0.dylib (compatibility and current version 1.0.0)
set_target_properties( mbcoupler PROPERTIES VERSION 0.0.0 SOVERSION 0 )
if ( APPLE )
  set_target_properties( mbcoupler PROPERTIES
    MACHO_COMPATIBILITY_VERSION 1.0.0
    MACHO_CURRENT_VERSION 1.0.0 )
endif ( )
if ( MOAB_HAVE_MPI )
  target_link_libraries( mbcoupler ${MPI_LIBRARIES} )
endif ( )

if ( MOAB_HAVE_NETCDF )
  set(netcdf_progs update_coords)
endif()

set( MOAB_HAVE_MBCOUPLER 1 )
install(
  TARGETS mbcoupler
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
  )
install(
  FILES ${MBCOUPLER_INCLUDE_SRCS}
  DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/mbcoupler
  )


# Tests, as in Makefile.am: elem_util_test, element_test, datacoupler_test and
# mbcoupler_test serial, parcoupler_test on 2 ranks; addfield and ssn_test build only.
if ( ENABLE_TESTING )
  set( MBCOUPLER_TEST_FLAGS "${MOAB_DEFINES} -DTEST -DIS_BUILDING_MB -DSRCDIR=${CMAKE_CURRENT_SOURCE_DIR} -DMESHDIR=${MOAB_ABSSRC_DIR}/MeshFiles/unittest" )
  macro( mbcoupler_exe name )
    add_executable( ${name} ${ARGN} )
    set_target_properties( ${name} PROPERTIES COMPILE_FLAGS "${MBCOUPLER_TEST_FLAGS}" )
    target_link_libraries( ${name} mbcoupler MOAB ${MPI_LIBRARIES} ${LAPACK_LIBRARIES} ${BLAS_LIBRARIES} )
  endmacro()

  mbcoupler_exe( elem_util_test ElemUtilTest.cpp )
  mbcoupler_exe( element_test ElementTest.cpp )
  mbcoupler_exe( datacoupler_test datacoupler_test.cpp )
  mbcoupler_exe( mbcoupler_test mbcoupler_test.cpp )
  mbcoupler_exe( addfield addfield.cpp )
  foreach( t elem_util_test element_test datacoupler_test mbcoupler_test )
    add_test( NAME ${t} COMMAND $<TARGET_FILE:${t}> WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR} )
  endforeach()
  if ( MOAB_HAVE_MPI )
    mbcoupler_exe( ssn_test ssn_test.cpp )
    add_test( NAME parcoupler_test
              COMMAND ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS} $<TARGET_FILE:mbcoupler_test> ${MPIEXEC_POSTFLAGS}
              WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR} )
    set_tests_properties( parcoupler_test PROPERTIES PROCESSORS 2 TIMEOUT 600 )
  endif ( )
endif ( ENABLE_TESTING )

moab_banner_remaining( general )
