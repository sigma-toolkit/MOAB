include_directories(
    ${CMAKE_SOURCE_DIR}/src
    ${CMAKE_SOURCE_DIR}/src/io
    ${CMAKE_SOURCE_DIR}/test
    ${CMAKE_BINARY_DIR}/src
    ${CMAKE_SOURCE_DIR}/src/parallel
)

set(TEST_COMP_FLAGS "-DMESHDIR=${MOAB_ABSSRC_DIR}/MeshFiles/unittest")

set( TESTS readutil_test.cpp VtkTest.cpp cub_file_test.cpp gmsh_test.cpp nastran_test.cpp ideas_test.cpp stl_test.cpp smf_test.cpp tqdcfr_test.cpp readrtt_test.cpp read_obj_test.cpp )
if( MOAB_HAVE_NETCDF )
  set( TESTS ${TESTS} exodus_test.cpp )
  set( TESTS ${TESTS} read_nc.cpp )
  set( TESTS ${TESTS} read_ucd_nc.cpp )
  set( TESTS ${TESTS} read_mpas_nc.cpp )
  set( TESTS ${TESTS} write_nc.cpp )
  set( TESTS ${TESTS} read_gcrm_nc.cpp )
  # Seam/pole vertex exactness for SCRIP input; also meaningful under mpiexec, where it
  # catches a vertex whose coordinates depend on which side of a seam the rank owns.
  set( TESTS ${TESTS} scrip_seam_test.cpp )
  # ClimateMetadata must describe only the file it came from, so a structured SCRIP grid
  # read before an unstructured h5m mesh cannot make the latter look rank-2.
  set( TESTS ${TESTS} scrip_metadata_test.cpp )
endif()

if(MOAB_HAVE_CCMIO)
  set( TESTS ${TESTS} ccmio_test.cpp )
endif()

if( MOAB_HAVE_CGNS )
  set( TESTS ${TESTS} cgns_test.cpp )
endif()

foreach( fname ${TESTS} )
  string( REPLACE ".cpp" "" base ${fname} )
  add_executable( ${base} ${CMAKE_SOURCE_DIR}/test/TestUtil.hpp ${fname})
  set_target_properties( ${base} PROPERTIES COMPILE_FLAGS "${TEST_COMP_FLAGS} ${MOAB_DEFINES}" )
  target_link_libraries( ${base} MOAB ${LAPACK_LIBRARIES} ${BLAS_LIBRARIES} )
  add_test( ${base} ${EXECUTABLE_OUTPUT_PATH}/${base} )
endforeach()

# The seam/pole invariants matter most in parallel: a rank that owns only one side of a seam
# used to get a different vertex than one that owned both, and no serial run can see that.
# Needs Zoltan, because a parallel SCRIP read partitions with RCBZOLTAN.
if( MOAB_HAVE_NETCDF AND MOAB_HAVE_MPI AND MPI_FOUND AND MOAB_HAVE_ZOLTAN )
  foreach( np 2 4 )
    add_test( NAME scrip_seam_test_np${np}
      COMMAND ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} ${np} ${MPIEXEC_PREFLAGS}
              ${EXECUTABLE_OUTPUT_PATH}/scrip_seam_test ${MPIEXEC_POSTFLAGS} )
    set_tests_properties( scrip_seam_test_np${np} PROPERTIES PROCESSORS ${np} TIMEOUT 300 )
  endforeach()
endif()

# Readers and writers for the supported file formats.
moab_banner_remaining( io )
