cmake_minimum_required( VERSION 3.20 )

set ( MOAB_ROOT "" CACHE PATH "Path to MOAB library installation" )
project( MOAB_Examples NONE )

# Imported shared libraries require platform properties that are normally set
# when project() enables a language. This property is harmless for imported
# targets and allows the first package pass to discover MOAB's compilers.
set_property(GLOBAL PROPERTY TARGET_SUPPORTS_SHARED_LIBS TRUE)
find_package(MOAB REQUIRED
  HINTS ${MOAB_ROOT} ${MOAB_ROOT}/lib/cmake/MOAB)

# Reuse the compilers and flags MOAB itself was built with.  The names exported
# by MOABConfig.cmake are MOAB_CFLAGS/MOAB_CXXFLAGS/MOAB_FCFLAGS - with no
# underscore before FLAGS - so they have to be spelled exactly that way here.
set ( CMAKE_C_COMPILER ${MOAB_CC} )
set ( CMAKE_CXX_COMPILER ${MOAB_CXX} )
set ( CMAKE_Fortran_COMPILER ${MOAB_FC} )
set ( CMAKE_C_FLAGS "${MOAB_CFLAGS}" )
set ( CMAKE_CXX_FLAGS "${MOAB_CXXFLAGS}" )
set ( CMAKE_Fortran_FLAGS "${MOAB_FCFLAGS}" )

enable_language(C)
enable_language(CXX)

# The add_test() calls below were dead without this: CTest never generated a
# test file for the examples tree, so `ctest` here reported "No tests found".
enable_testing()

if ( ENABLE_IMESH )
  enable_language(Fortran)
endif ( ENABLE_IMESH )

# Re-run dependency discovery after the relevant languages are enabled.
find_package(MOAB REQUIRED
  HINTS ${MOAB_ROOT} ${MOAB_ROOT}/lib/cmake/MOAB)

message ( "++ Found MOAB configuration details at: ${MOAB_DIR}" )
# MOAB may have been configured against MPI through FindMPI rather than through
# the compiler wrappers, in which case MOAB_CC/MOAB_CXX are the plain compilers
# and nothing above supplies the MPI headers.  Locate MPI ourselves so that
# moab_mpi.h can find mpi.h either way.
if ( MOAB_USE_MPI )
  find_package( MPI REQUIRED )
endif ( MOAB_USE_MPI )

set ( BEGINNER_EXAMPLES
  beginner/mbex1.cpp
  beginner/mbex2.cpp
  beginner/mbex3.cpp
  beginner/mbex4.cpp
)

set ( BASIC_EXAMPLES
  basic/ErrorHandlingSimulation.cpp
  basic/GetEntities.cpp
  basic/HelloMOAB.cpp
  basic/ReadWriteTest.cpp
  basic/SetsNTags.cpp
  basic/StructuredMeshSimple.cpp
  basic/TestErrorHandling.cpp
  basic/TestExodusII.cpp
  basic/UniformRefinement.cpp
)

if ( MOAB_USE_MPI )
  set ( BASIC_EXAMPLES ${BASIC_EXAMPLES}
                basic/HelloParMOAB.cpp
                basic/TestErrorHandlingPar.cpp
    )
endif ( MOAB_USE_MPI )

set ( INTERMEDIATE_EXAMPLES
  intermediate/DirectAccessNoHoles.cpp
  intermediate/DirectAccessWithHoles.cpp
  intermediate/LoadPartial.cpp
  intermediate/PointInElementSearch.cpp
)
if ( MOAB_USE_MPI )
  set ( INTERMEDIATE_EXAMPLES ${INTERMEDIATE_EXAMPLES}
                              intermediate/ReduceExchangeTags.cpp
    )
endif ( MOAB_USE_MPI )

set ( ADVANCED_EXAMPLES
  advanced/CrystalRouterExample.cpp
  advanced/ExtrudePoly.cpp
  advanced/LloydRelaxation.cpp
  advanced/VisTags.cpp
)
if ( MOAB_USE_MPI )
  set ( ADVANCED_EXAMPLES ${ADVANCED_EXAMPLES}
                          advanced/GenLargeMesh.cpp
    )
  find_path( MBCOUPLER_INCLUDE_DIR mbcoupler/Coupler.hpp HINTS ${MOAB_ROOT}/include )
  find_library( MBCOUPLER_LIBRARY mbcoupler HINTS ${MOAB_ROOT}/lib )
  if ( MBCOUPLER_INCLUDE_DIR AND MBCOUPLER_LIBRARY )
    set ( ADVANCED_EXAMPLES ${ADVANCED_EXAMPLES} advanced/CoupleMGen.cpp )
    set ( CoupleMGen_DEPS ${MBCOUPLER_LIBRARY} )
    set ( CoupleMGen_DEFINES -DMOAB_HAVE_MBCOUPLER )
  endif ()
endif ( MOAB_USE_MPI )

if ( MOAB_USE_MPI AND MOAB_USE_TEMPESTREMAP )
  set ( ADVANCED_EXAMPLES ${ADVANCED_EXAMPLES}
                          advanced/ParallelRemapTemplate.cpp
    )
endif ( MOAB_USE_MPI AND MOAB_USE_TEMPESTREMAP )

set ( FORTRAN_EXAMPLES
  fortran/DirectAccessNoHolesF90.F90
)
if ( MOAB_USE_MPI )
  set ( FORTRAN_EXAMPLES ${FORTRAN_EXAMPLES}
          fortran/PushParMeshIntoMoabF90.F90
          fortran/MigrateMesh.F90
    )
endif ( MOAB_USE_MPI )

set ( APPS_EXAMPLES
  apps/earth/ContinentsOnGlobe.cpp
  apps/earth/BoundaryContinents.cpp
  apps/earth/addPCdata.cpp
)

# MOAB's own headers, plus the third-party headers its public headers include
# (Eigen from Matrix3.hpp, NetCDF/TempestRemap from the climate headers, ...).
include_directories(${MOAB_INCLUDE_DIRS} ${MOAB_PACKAGE_INCLUDES})
if ( MOAB_USE_MPI )
  include_directories(${MPI_CXX_INCLUDE_PATH})
endif ( MOAB_USE_MPI )

set ( ALLCXXEXAMPLES ${BEGINNER_EXAMPLES} ${BASIC_EXAMPLES} ${INTERMEDIATE_EXAMPLES} ${ADVANCED_EXAMPLES} ${APPS_EXAMPLES} )

# A few examples require a mesh file on the command line rather than falling
# back to a default, so give them one when CTest runs them. Same "<base>_..."
# convention as the per-example dependency lists above.
set ( UniformRefinement_TEST_ARGS "${MOAB_MESH_DIR}/32hex_ef.h5m" )

set ( EXAMPLE_LIBRARIES ${MOAB_LIBRARIES} )
if ( MOAB_USE_MPI )
  list ( APPEND EXAMPLE_LIBRARIES ${MPI_CXX_LIBRARIES} )
endif ( MOAB_USE_MPI )

foreach( fname ${ALLCXXEXAMPLES} )
  string( REPLACE ".cpp" "" base ${fname} )
  get_filename_component(base ${base} NAME_WE)
  message("-- Driver [${base}] (C++ sources) :: ${fname}")
  add_executable( ${base} ${fname})
  set_target_properties( ${base} PROPERTIES COMPILE_FLAGS "'-DMESH_DIR=\"${MOAB_MESH_DIR}\"' ${TEST_COMP_FLAGS} ${MOAB_DEFINES} ${${base}_DEFINES}" )
  if ( base STREQUAL "ParallelRemapTemplate" )
    set_target_properties( ${base} PROPERTIES CXX_STANDARD 17 CXX_STANDARD_REQUIRED ON CXX_EXTENSIONS OFF )
  endif()
  target_link_libraries( ${base} LINK_PUBLIC ${${base}_DEPS} ${EXAMPLE_LIBRARIES} )
  add_test( NAME ${base} COMMAND $<TARGET_FILE:${base}> ${${base}_TEST_ARGS} )
endforeach()

#set ( CMAKE_Fortran_COMPILER ${MOAB_FC} )
if ( ENABLE_IMESH )
  foreach( fname ${FORTRAN_EXAMPLES} )
    string( REPLACE ".F90" "" base ${fname} )
    get_filename_component(base ${base} NAME_WE)
    message("-- Driver [${base}] (F90 sources) :: ${fname}")
    add_executable( ${base} ${fname})
    set_target_properties( ${base} PROPERTIES COMPILE_FLAGS "'-DMESH_DIR=\"${MOAB_MESH_DIR}\"' ${TEST_COMP_FLAGS} ${MOAB_DEFINES}" LINKER_LANGUAGE Fortran )
    target_link_libraries( ${base} LINK_PUBLIC ${IMESH_LIBRARIES} )
    add_test( NAME ${base} COMMAND $<TARGET_FILE:${base}> ${${base}_TEST_ARGS} )
  endforeach()
endif ( ENABLE_IMESH )
