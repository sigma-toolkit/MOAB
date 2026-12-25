include_directories(
    ${CMAKE_CURRENT_SOURCE_DIR}
    ${CMAKE_SOURCE_DIR}/src
    ${CMAKE_BINARY_DIR}/src
    ${CMAKE_SOURCE_DIR}/src/io
    ${CMAKE_SOURCE_DIR}/src/parallel
    ${CMAKE_BINARY_DIR}/src/parallel )

add_subdirectory(io)
if( MOAB_HAVE_HDF5 )
  add_subdirectory(h5file)
endif()
add_subdirectory(obb)
if( MOAB_HAVE_HDF5 )
  add_subdirectory(tool_regression)
endif()
add_subdirectory(perf)

set(TEST_COMP_FLAGS "-DMESHDIR=${MOAB_ABSSRC_DIR}/MeshFiles/unittest")

set( TESTS range_test.cpp
           verdict_test.cpp
           test_Matrix3.cpp
           scdseq_test.cpp
           scd_test_partn.cpp
           test_adj.cpp
           GeomUtilTests.cpp
           oriented_box_test.cpp
           adaptive_kd_tree_tests.cpp
           kd_tree_test.cpp
           bsp_tree_test.cpp
           reorder_test.cpp
           elem_eval_test.cpp
           VarLenTagTest.cpp
           TagTest.cpp
           spatial_locator_test.cpp
           bsp_tree_poly_test.cpp
           test_prog_opt.cpp
           coords_connect_iterate.cpp
           urefine_mesh_test.cpp
           adj_moab_test.cpp
           test_boundbox.cpp
           spherical_area_test.cpp
           arc_intx_tests.cpp
           intx_in_plane_test.cpp
           intx_on_sphere_test.cpp
           intx_sliver_test.cpp
           dual_test.cpp
           test_determinism.cpp
           hireconst_test.cpp
           mgen_test.cpp
           gnom_project_test.cpp )

if(MOAB_HAVE_HDF5)
  set( TESTS ${TESTS}
             lloyd_smoother_test.cpp
             mhdf_public_test.cpp
             mergemesh_test.cpp
             mbfacet_test.cpp
             mbground_test.cpp
             gttool_test.cpp
             restore_topo_geom_incl_test.cpp
             crop_vol_test.cpp
	     gqt_simple_test.cpp
	     gqt_rayfire_test.cpp
	     gqt_pointinvol_test.cpp
            gqt_findvol_test.cpp
	     test_geom_gqt.cpp)
  set( HDF5_C_TESTS  imoab_test.c )
endif()

if(MOAB_HAVE_NETCDF)
  set ( TESTS ${TESTS}
              intx_rll_cs_sphere_test.cpp
              intx_orientation_test.cpp )
endif()

foreach( fname ${HDF5_C_TESTS} )
  string( REPLACE ".c" "" base ${fname} )
  add_executable( ${base} ${fname})
  set_target_properties( ${base} PROPERTIES COMPILE_FLAGS "${TEST_COMP_FLAGS} ${MOAB_DEFINES} -DTEST" )
  target_link_libraries( ${base} MOAB )
  add_test( ${base} ${EXECUTABLE_OUTPUT_PATH}/${base} )
endforeach()

foreach( fname ${TESTS} )
  string( REPLACE ".cpp" "" base ${fname} )
  add_executable( ${base} ${CMAKE_SOURCE_DIR}/test/TestUtil.hpp ${fname})
  set_target_properties( ${base} PROPERTIES COMPILE_FLAGS "${TEST_COMP_FLAGS} ${MOAB_DEFINES} -DTEST" )
  target_link_libraries( ${base} MOAB )
  add_test( ${base} ${EXECUTABLE_OUTPUT_PATH}/${base} )
endforeach()

# High-order reconstruction on a uniformly refined mesh (needs the geometry helper)
add_executable( uref_hirec_test ${CMAKE_SOURCE_DIR}/test/TestUtil.hpp uref_hirec_test.cpp geomObject.cpp )
set_target_properties( uref_hirec_test PROPERTIES COMPILE_FLAGS "${TEST_COMP_FLAGS} ${MOAB_DEFINES} -DTEST" )
target_link_libraries( uref_hirec_test MOAB )
add_test( uref_hirec_test ${EXECUTABLE_OUTPUT_PATH}/uref_hirec_test )

# kd-tree utilities the autotools build compiles with the tests (not run as tests)
foreach( base kd_tree_tool kd_tree_time )
  add_executable( ${base} ${base}.cpp )
  set_target_properties( ${base} PROPERTIES COMPILE_FLAGS "${TEST_COMP_FLAGS} ${MOAB_DEFINES} -DIS_BUILDING_MB" )
  target_link_libraries( ${base} MOAB )
endforeach()

# iMOAB from Fortran (the C version is imoab_test above)
if( MOAB_HAVE_HDF5 AND ENABLE_FORTRAN AND NOT MOAB_FORCE_32_BIT_HANDLES )
  add_executable( imoab_testF imoab_testF.F90 )
  set_property( TARGET imoab_testF PROPERTY LINKER_LANGUAGE Fortran )
  target_compile_definitions( imoab_testF PRIVATE "MESHDIR2=\"${MOAB_ABSSRC_DIR}/MeshFiles/unittest\"" )
  target_link_libraries( imoab_testF MOAB )
  if( MOAB_HAVE_MPI )
    target_link_libraries( imoab_testF ${MPI_Fortran_LIBRARIES} )
  endif()
  add_test( imoab_testF ${EXECUTABLE_OUTPUT_PATH}/imoab_testF )
endif()

if(MOAB_HAVE_TEMPESTREMAP)
  set( MBTR_TESTS imoab_remap.cpp test_remapping.cpp )
  
  foreach( fname ${MBTR_TESTS} )
    string( REPLACE ".cpp" "" base ${fname} )
    add_executable( ${base} ${CMAKE_SOURCE_DIR}/test/TestUtil.hpp ${fname})
    set_target_properties( ${base} PROPERTIES COMPILE_FLAGS "${TEST_COMP_FLAGS} ${MOAB_DEFINES} -DTEST" )
    target_link_libraries( ${base} MOAB ${TEMPESTREMAP_LIBRARIES} )
    add_test( ${base} ${EXECUTABLE_OUTPUT_PATH}/${base} )
  endforeach()

endif()

if(ENABLE_PYMOAB)
  ADD_SUBDIRECTORY(pymoab)
  find_package(
    Python
    COMPONENTS Interpreter
    REQUIRED
  )
  SET(PYMOAB_TESTS test_core test_hom test_scd test_range test_tag test_topo_util test_skinner)
  FOREACH(pymoab_test ${PYMOAB_TESTS})
    ADD_TEST(NAME pymoab_${pymoab_test}
      COMMAND "env" "LD_LIBRARY_PATH=${CMAKE_BINARY_DIR}/lib/:$ENV{LD_LIBRARY_PATH}" "PYTHONPATH=${PROJECT_BINARY_DIR}/Testing:$ENV{PYTHONPATH}" "${Python_EXECUTABLE}" "${pymoab_test}.py"
      WORKING_DIRECTORY "${CMAKE_BINARY_DIR}/test/pymoab/")
  ENDFOREACH(pymoab_test)
endif()

add_executable( TestTypeSequenceManager ${CMAKE_SOURCE_DIR}/test/TestUtil.hpp TestTypeSequenceManager.cpp)
set_target_properties( TestTypeSequenceManager PROPERTIES COMPILE_FLAGS "${TEST_COMP_FLAGS} ${MOAB_DEFINES} -DTEST -DIS_BUILDING_MB" )

set(TestTypeSequenceManager_LIBS MOAB )
if(${Threads_FOUND})
  list(APPEND TestTypeSequenceManager_LIBS Threads::Threads)
endif()
target_link_libraries(TestTypeSequenceManager ${TestTypeSequenceManager_LIBS})

add_test( TestTypeSequenceManager ${EXECUTABLE_OUTPUT_PATH}/TestTypeSequenceManager )

#Test_MBMeshSet.cpp
add_executable( Test_MBMeshSet ${CMAKE_SOURCE_DIR}/test/TestUtil.hpp Test_MBMeshSet.cpp)
set_target_properties( Test_MBMeshSet PROPERTIES COMPILE_FLAGS "${TEST_COMP_FLAGS} ${MOAB_DEFINES} -DTEST -DIS_BUILDING_MB" )
target_link_libraries( Test_MBMeshSet MOAB  )
add_test( Test_MBMeshSet ${EXECUTABLE_OUTPUT_PATH}/Test_MBMeshSet )

find_program( ZCAT_EXE NAMES zcat gzcat )
if(ZCAT_EXE AND NOT WIN32)
  add_custom_command( OUTPUT mb_big_test.g
                      COMMAND ${ZCAT_EXE} < ${MOAB_SOURCE_DIR}/MeshFiles/unittest/mb_big_test.g.gz > mb_big_test.g
                      DEPENDS ${MOAB_SOURCE_DIR}/MeshFiles/unittest/mb_big_test.g.gz )
  add_custom_command( OUTPUT cell1.gen
                      COMMAND ${ZCAT_EXE} < ${MOAB_SOURCE_DIR}/MeshFiles/unittest/cell1.gen.gz > cell1.gen
                      DEPENDS ${MOAB_SOURCE_DIR}/MeshFiles/unittest/cell1.gen.gz )
  add_custom_command( OUTPUT cell2.gen
                      COMMAND ${ZCAT_EXE} < ${MOAB_SOURCE_DIR}/MeshFiles/unittest/cell2.gen.gz > cell2.gen
                      DEPENDS ${MOAB_SOURCE_DIR}/MeshFiles/unittest/cell2.gen.gz)

  add_custom_target(moab_test_files DEPENDS mb_big_test.g cell1.gen cell2.gen)

  #MBTest.cpp:
  set_source_files_properties( MBTest.cpp
                               COMPILE_FLAGS "-DSRCDIR=${CMAKE_CURRENT_SOURCE_DIR} ${TEST_COMP_FLAGS}" )
  add_executable( moab_test MBTest.cpp )
  target_link_libraries( moab_test MOAB  )
  add_dependencies(moab_test moab_test_files)
  add_test( TestMOAB ${EXECUTABLE_OUTPUT_PATH}/moab_test )
endif()

add_executable( var_len_test_no_template VarLenTagTest.cpp )
set_source_files_properties( VarLenTagTest.cpp
  COMPILE_FLAGS "-DMOAB_TEMPLATE_SPECIALIZATION ${MOAB_DEFINES} ${TEST_COMP_FLAGS}" )
target_link_libraries( var_len_test_no_template MOAB  )
add_test( var_len_test_no_template ${EXECUTABLE_OUTPUT_PATH}/var_len_test_no_template )

add_executable( mbcn_test mbcn_test.cpp )
set_target_properties( mbcn_test PROPERTIES
  COMPILE_FLAGS "-DMOAB_TEMPLATE_SPECIALIZATION ${MOAB_DEFINES} ${TEST_COMP_FLAGS}" )
target_link_libraries( mbcn_test MOAB  )
add_test( mbcn_test ${EXECUTABLE_OUTPUT_PATH}/mbcn_test )

# Same test program as autotools; compiling src/FileOptions.cpp again with -DTEST would put a
# second copy of moab::FileOptions next to the one in libMOAB.
add_executable( file_options_test fileopts_test.cpp )
set_source_files_properties( fileopts_test.cpp
                             COMPILE_FLAGS "-DTEST ${MOAB_DEFINES} ${TEST_COMP_FLAGS}" )
target_link_libraries( file_options_test MOAB  )
add_test( file_options_test ${EXECUTABLE_OUTPUT_PATH}/file_options_test )

add_executable( homxform_test homxform_test.cpp )
set_source_files_properties( homxform_test.cpp
                             COMPILE_FLAGS "${MOAB_DEFINES} ${TEST_COMP_FLAGS}" )
target_link_libraries( homxform_test MOAB  )
add_test( TestHomXform ${EXECUTABLE_OUTPUT_PATH}/homxform_test )

add_executable( xform_test affinexform_test.cpp )
set_source_files_properties( affinexform_test.cpp
                             COMPILE_FLAGS "${MOAB_DEFINES} ${TEST_COMP_FLAGS}" )
target_link_libraries( xform_test MOAB  )
add_test( xform_test ${EXECUTABLE_OUTPUT_PATH}/xform_test )

if ( MOAB_HAVE_MPI AND MPI_FOUND )

  add_executable ( mbparallelcomm_test parallel/mbparallelcomm_test.cpp )
  target_link_libraries( mbparallelcomm_test MOAB  )
  set_source_files_properties( parallel/mbparallelcomm_test.cpp
    COMPILE_FLAGS "-DIS_BUILDING_MB ${MOAB_DEFINES} ${TEST_COMP_FLAGS}" )
  add_test( TestParallelComm-BcastDelete
    ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
    ${EXECUTABLE_OUTPUT_PATH}/mbparallelcomm_test ${MPIEXEC_POSTFLAGS} 0 ${CMAKE_SOURCE_DIR}/parallel/ptest.cub )
  add_test( TestParallelComm-ReadDelete
    ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
    ${EXECUTABLE_OUTPUT_PATH}/mbparallelcomm_test ${MPIEXEC_POSTFLAGS} -1 ${CMAKE_SOURCE_DIR}/parallel/ptest.cub )
  add_test( TestParallelComm-ReadParallel
    ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
    ${EXECUTABLE_OUTPUT_PATH}/mbparallelcomm_test ${MPIEXEC_POSTFLAGS} -2 ${CMAKE_SOURCE_DIR}/parallel/ptest.cub )
  add_test( TestParallelComm-Broadcast
    ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
    ${EXECUTABLE_OUTPUT_PATH}/mbparallelcomm_test ${MPIEXEC_POSTFLAGS} -3 ${CMAKE_SOURCE_DIR}/parallel/ptest.cub )

  if ( MOAB_HAVE_HDF5 )
    include_directories(
      ${HDF5_INCLUDES}
      ${CMAKE_SOURCE_DIR}/src/io/mhdf/include
    )
    set_source_files_properties( parallel/mhdf_parallel.c
      COMPILE_FLAGS "-DTEST ${MOAB_DEFINES} ${TEST_COMP_FLAGS}" )
    add_executable( mhdf_parallel parallel/mhdf_parallel.c )
    target_link_libraries( mhdf_parallel MOAB )
    add_test( TestMHDFParallel ${EXECUTABLE_OUTPUT_PATH}/mhdf_parallel )

    set_source_files_properties( parallel/parmerge_test.cpp
      COMPILE_FLAGS "-DTEST ${MOAB_DEFINES} ${TEST_COMP_FLAGS}" )
    add_executable( parmerge_test parallel/parmerge_test.cpp )
    target_link_libraries( parmerge_test MOAB )
    add_test( Testparmerge_test ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS} ${EXECUTABLE_OUTPUT_PATH}/parmerge_test ${MPIEXEC_POSTFLAGS}  )

  endif ( MOAB_HAVE_HDF5 )

  # Shared vertices must get identical coordinates on every rank after a tolerant merge.
  set_source_files_properties( parallel/parmerge_coords_test.cpp
    COMPILE_FLAGS "-DTEST ${MOAB_DEFINES} ${TEST_COMP_FLAGS}" )
  add_executable( parmerge_coords_test parallel/parmerge_coords_test.cpp )
  target_link_libraries( parmerge_coords_test MOAB )
  foreach( np 2 3 4 )
    add_test( Testparmerge_coords_np${np} ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} ${np} ${MPIEXEC_PREFLAGS}
              ${EXECUTABLE_OUTPUT_PATH}/parmerge_coords_test ${MPIEXEC_POSTFLAGS} )
  endforeach()

  set_source_files_properties( parallel/parallel_unit_tests.cpp
    COMPILE_FLAGS "-DTEST ${MOAB_DEFINES} ${TEST_COMP_FLAGS}" )
  add_executable ( parallel_unit_tests parallel/parallel_unit_tests.cpp )
  target_link_libraries( parallel_unit_tests MOAB )
  add_test( TestParallel
    ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS} ${EXECUTABLE_OUTPUT_PATH}/parallel_unit_tests ${MPIEXEC_POSTFLAGS} )

  # Parallel reads of MPAS and GCRM files, with a gather set on one rank; as in autotools, GCRM needs NetCDF
  set( NC_PAR_TESTS )
  if( MOAB_HAVE_NETCDF OR MOAB_HAVE_PNETCDF )
    list( APPEND NC_PAR_TESTS mpastrvpart )
  endif()
  if( MOAB_HAVE_NETCDF )
    list( APPEND NC_PAR_TESTS gcrm_par )
  endif()
  foreach( base ${NC_PAR_TESTS} )
    set_source_files_properties( parallel/${base}.cpp
      COMPILE_FLAGS "-DTEST ${MOAB_DEFINES} ${TEST_COMP_FLAGS}" )
    add_executable( ${base} parallel/${base}.cpp )
    target_link_libraries( ${base} MOAB )
    foreach( np 2 4 )
      add_test( NAME ${base}_np${np}
                COMMAND ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} ${np} ${MPIEXEC_PREFLAGS}
                        ${EXECUTABLE_OUTPUT_PATH}/${base} ${MPIEXEC_POSTFLAGS} )
      set_tests_properties( ${base}_np${np} PROPERTIES PROCESSORS ${np} TIMEOUT 300 )
    endforeach()
  endforeach()

  set_source_files_properties( parallel/pcomm_serial.cpp
    COMPILE_FLAGS "-DTEST ${MOAB_DEFINES} ${TEST_COMP_FLAGS}" )
  add_executable ( pcomm_serial parallel/pcomm_serial.cpp )
  target_link_libraries( pcomm_serial MOAB  )
  add_test( TestPCommSerial
    ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
    ${EXECUTABLE_OUTPUT_PATH}/pcomm_serial ${MPIEXEC_POSTFLAGS} 1 ${MOAB_SOURCE_DIR}/MeshFiles/unittest/ptest.cub )


  if(MOAB_HAVE_TEMPESTREMAP)
    set( MBTR_TESTS parallel/imoab_coupler.cpp parallel/imoab_coupler_bilin.cpp parallel/imoab_coupler_twohop.cpp
                    parallel/imoab_domain_culling.cpp parallel/imoab_map_r2l.cpp parallel/imoab_map_target.cpp
                    parallel/imoab_ptest2.cpp parallel/imoab_read_compute_map.cpp
                    parallel/imoab_scrip.cpp parallel/imoab_setwithGid.cpp parallel/imoab_phatm_ocn_coupler.cpp
                    parallel/imoab_apg2_ol_coupler.cpp parallel/imoab_spmv_bfb.cpp
                    parallel/imoab_dualmap_caas.cpp parallel/imoab_gll_target.cpp )
    
    foreach( fname ${MBTR_TESTS} )
      string( REPLACE ".cpp" "" base ${fname} )
      string( REPLACE "parallel/" "" noparbase ${base} )
      add_executable( ${noparbase} ${CMAKE_SOURCE_DIR}/test/TestUtil.hpp ${fname})
      set_target_properties( ${noparbase} PROPERTIES COMPILE_FLAGS "${TEST_COMP_FLAGS} ${MOAB_DEFINES} -DTEST" )
      target_link_libraries( ${noparbase} MOAB ${TEMPESTREMAP_LIBRARIES} )
      add_test( ${noparbase} ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS} ${EXECUTABLE_OUTPUT_PATH}/${noparbase} ${MPIEXEC_POSTFLAGS} )
    endforeach()

    # SharedDofDirectory + GllRowAssembler: assembled values must be bit-identical to the
    # single-rank result, so the same executable runs at several rank counts.
    add_executable( gll_assembly_test ${CMAKE_SOURCE_DIR}/test/TestUtil.hpp parallel/gll_assembly_test.cpp )
    set_target_properties( gll_assembly_test PROPERTIES COMPILE_FLAGS "${TEST_COMP_FLAGS} ${MOAB_DEFINES} -DTEST" )
    target_link_libraries( gll_assembly_test MOAB ${TEMPESTREMAP_LIBRARIES} )
    foreach( np 1 2 3 4 )
      add_test( NAME gll_assembly_test_np${np}
                COMMAND ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} ${np} ${MPIEXEC_PREFLAGS}
                        ${EXECUTABLE_OUTPUT_PATH}/gll_assembly_test ${MPIEXEC_POSTFLAGS} )
      set_tests_properties( gll_assembly_test_np${np} PROPERTIES LABELS "mbtempest_se" PROCESSORS ${np} TIMEOUT 120 )
    endforeach()

    # TempestRemapper::AppendCoverageEntities keeps the TempestRemap coverage mesh in step with
    # the coverage entity list (the row assembly of a continuous-GLL target extends both).
    add_executable( coverage_extend_test ${CMAKE_SOURCE_DIR}/test/TestUtil.hpp parallel/coverage_extend_test.cpp )
    set_target_properties( coverage_extend_test PROPERTIES COMPILE_FLAGS "${TEST_COMP_FLAGS} ${MOAB_DEFINES} -DTEST" )
    target_link_libraries( coverage_extend_test MOAB ${TEMPESTREMAP_LIBRARIES} )
    add_test( NAME coverage_extend_test
              COMMAND ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
                      ${EXECUTABLE_OUTPUT_PATH}/coverage_extend_test ${MPIEXEC_POSTFLAGS} )
    set_tests_properties( coverage_extend_test PROPERTIES LABELS "mbtempest_se" TIMEOUT 120 )

    # TempestRemapper::MeshHasBoundary answers for the mesh as a whole: the two-rank cases put
    # the hole on the partition cut, where no rank can see it in its own share.
    add_executable( mesh_boundary_test ${CMAKE_SOURCE_DIR}/test/TestUtil.hpp parallel/mesh_boundary_test.cpp )
    set_target_properties( mesh_boundary_test PROPERTIES COMPILE_FLAGS "${TEST_COMP_FLAGS} ${MOAB_DEFINES} -DTEST" )
    target_link_libraries( mesh_boundary_test MOAB ${TEMPESTREMAP_LIBRARIES} )
    foreach( np 1 2 )
      add_test( NAME mesh_boundary_test_np${np}
                COMMAND ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} ${np} ${MPIEXEC_PREFLAGS}
                        ${EXECUTABLE_OUTPUT_PATH}/mesh_boundary_test ${MPIEXEC_POSTFLAGS} )
      set_tests_properties( mesh_boundary_test_np${np} PROPERTIES LABELS "mbtempest_se" PROCESSORS ${np}
                            TIMEOUT 120 )
    endforeach()

    # iMOAB BfB / tolerance / exit-code regression harness.
    #
    # Each config under test/parallel/regression/configs/ becomes one CTest
    # test, gated on MOAB_HAVE_TEMPESTREMAP (this whole block) and run when
    # the user invokes `ctest`. Pass/fail comes from the dispatcher's exit
    # code: 0 = harness succeeded, non-zero = a BfB/tolerance/exit-code
    # check failed for that config.
    #
    # Selecting just these from ctest:
    #     ctest -L imoab_bfb
    # Excluding them from a wider ctest run:
    #     ctest -LE imoab_bfb
    # One-shot convenience target (mirrors `make imoabcheck` in autotools):
    #     cmake --build <builddir> --target imoab_bfb_check
    #
    # The dispatcher honors IMOAB_BINDIR to resolve binary locations
    # (CMake puts them in ${EXECUTABLE_OUTPUT_PATH}, autotools in
    # ${MOAB_BUILD}/test/parallel); MBCMPFILES is the h5m comparator the
    # tol-mode configs require. Both are wired through ENVIRONMENT below.
    set(_imoab_bfb_configs
        dualmap_caas spmv_bfb gll_target_fv_cgll gll_target_cgll_cgll
        coupler coupler_bfb coupler_bilin coupler_twohop
        map_target read_compute_map map_r2l
        phatm_ocn_coupler domain_culling scrip setwithgid ptest2)

    set(_imoab_bfb_dispatcher
        ${CMAKE_SOURCE_DIR}/test/parallel/regression/imoab_test_runner.sh)
    set(_imoab_bfb_env
        "MOAB_BUILD=${CMAKE_BINARY_DIR}"
        "MOAB_MESH_DIR=${CMAKE_SOURCE_DIR}/MeshFiles"
        "MPIRUN=${MPIEXEC_EXECUTABLE}"
        "MBCMPFILES=${EXECUTABLE_OUTPUT_PATH}/mbcmpfiles"
        "IMOAB_BINDIR=${EXECUTABLE_OUTPUT_PATH}")

    foreach(_cfg ${_imoab_bfb_configs})
      add_test(NAME imoab_bfb_${_cfg}
               COMMAND ${_imoab_bfb_dispatcher} ${_cfg})
      set_tests_properties(imoab_bfb_${_cfg} PROPERTIES
        LABELS "imoab_bfb"
        ENVIRONMENT "${_imoab_bfb_env}")
    endforeach()

    add_custom_target(imoab_bfb_check
      COMMAND ${CMAKE_CTEST_COMMAND} --output-on-failure -L imoab_bfb
      COMMENT "Running all iMOAB BfB regression configs via ctest")

    # Fortran tests
    set( MBTRF_TESTS )
    if ( ENABLE_FORTRAN )
      set( MBTRF_TESTS parallel/imoab_ptest.F parallel/imoab_coupler_fortran.F90 parallel/imoab_coupler_caas.F90  )
    endif ( ENABLE_FORTRAN )

    foreach( fname ${MBTRF_TESTS} )
      string( REPLACE ".F90" "" base ${fname} ) # For F90
      string( REPLACE ".F" "" base ${base} ) # For F77
      string( REPLACE "parallel/" "" noparbase ${base} )
      add_executable( ${noparbase} ${CMAKE_SOURCE_DIR}/test/TestUtil.hpp ${fname})
      set_property(TARGET ${noparbase} PROPERTY LINKER_LANGUAGE Fortran)
      set_target_properties( ${noparbase} PROPERTIES COMPILE_FLAGS "${TEST_COMP_FLAGS} ${MOAB_DEFINES} -DTEST" )
      target_link_libraries( ${noparbase} MOAB ${TEMPESTREMAP_LIBRARIES} )
      add_test( ${noparbase} ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS} ${EXECUTABLE_OUTPUT_PATH}/${noparbase} ${MPIEXEC_POSTFLAGS} )
    endforeach()


  endif()


  # The parallel tests of test/parallel/Makefile.am, run as autotools runs them: 2 ranks, no arguments.
  function( moab_add_parallel_test base )
    cmake_parse_arguments( _pt "" "" "SOURCES" ${ARGN} )
    if( NOT _pt_SOURCES )
      set( _pt_SOURCES parallel/${base}.cpp )
    endif()
    add_executable( ${base} ${CMAKE_SOURCE_DIR}/test/TestUtil.hpp ${_pt_SOURCES} )
    target_include_directories( ${base} PRIVATE ${CMAKE_SOURCE_DIR}/test/parallel ${CMAKE_SOURCE_DIR}/src/IntxMesh
                                ${CMAKE_SOURCE_DIR}/src/io/mhdf/include )
    set_target_properties( ${base} PROPERTIES COMPILE_FLAGS
      "${TEST_COMP_FLAGS} ${MOAB_DEFINES} -DTEST -DIS_BUILDING_MB -DSRCDIR=${CMAKE_SOURCE_DIR}/test/parallel" )
    target_link_libraries( ${base} MOAB )
    add_test( NAME ${base}
              COMMAND ${MPIEXEC} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS} $<TARGET_FILE:${base}> ${MPIEXEC_POSTFLAGS} )
    set_tests_properties( ${base} PROPERTIES PROCESSORS 2 TIMEOUT 600 )
  endfunction()

  foreach( base pcomm_unit scdtest par_spatial_locator_test uber_parallel_test hireconst_test_parallel )
    moab_add_parallel_test( ${base} )
  endforeach()
  if( MOAB_HAVE_HDF5_PARALLEL )
    foreach( base parallel_hdf5_test parallel_write_test augment_with_ghosts migrate_test ghost_thin_layers
                  commgraph_test par_intx_sph )
      moab_add_parallel_test( ${base} )
    endforeach()
    moab_add_parallel_test( parallel_adj SOURCES adj_moab_test.cpp )
    moab_add_parallel_test( uref_hirec_test_parallel SOURCES parallel/uref_hirec_test_parallel.cpp geomObject.cpp )
    if( MOAB_HAVE_ZOLTAN )
      moab_add_parallel_test( migrate_nontrivial )
    endif()
    if( MOAB_HAVE_TEMPESTREMAP AND MOAB_HAVE_NETCDF )
      moab_add_parallel_test( test_mapweights_bcast )
    endif()
  endif()
  if( MOAB_HAVE_NETCDF OR MOAB_HAVE_PNETCDF )
    foreach( base scdpart ucdtrvpart read_esmf )
      moab_add_parallel_test( ${base} )
    endforeach()
    moab_add_parallel_test( read_nc_par SOURCES io/read_nc.cpp )
  endif()
  if( MOAB_HAVE_PNETCDF )
    moab_add_parallel_test( write_nc_par SOURCES io/write_nc.cpp )
  endif()

  # Parallel utilities the autotools build compiles with the tests (not run as tests)
  set( _moab_par_utils partcheck structured3 )
  if( MOAB_HAVE_HDF5_PARALLEL )
    list( APPEND _moab_par_utils parmerge )
  endif()
  foreach( base ${_moab_par_utils} )
    add_executable( ${base} parallel/${base}.cpp )
    set_target_properties( ${base} PROPERTIES COMPILE_FLAGS "${TEST_COMP_FLAGS} ${MOAB_DEFINES} -DIS_BUILDING_MB" )
    target_link_libraries( ${base} MOAB )
  endforeach()

endif ( MOAB_HAVE_MPI AND MPI_FOUND )

# mbtempest regression test suite (CTest-based CLI tests)
if(MOAB_HAVE_TEMPESTREMAP AND MOAB_BUILD_MBTEMPEST_TESTS)
  add_subdirectory(mbtempest_regression)
endif()

# ------------------------------------------------------------------------------------------
# ctest banners. Everything registered here is a mesh test unless it reads or writes a file
# format (io), exercises the iMOAB interface (iMOAB), or drives something else on top of the
# mesh rather than the mesh itself (general).
# ------------------------------------------------------------------------------------------
moab_banner_matching( io "^(mhdf_public_test|TestMHDFParallel|file_options_test)$" )
moab_banner_matching( iMOAB "^imoab_" )
moab_banner_matching( general "^(test_remapping$|gll_assembly_test|test_prog_opt$)" )
moab_banner_remaining( core )
