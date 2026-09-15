# Config file for MOAB; use the CMake find_package() function to pull this into
# your own CMakeLists.txt file.
#
# Preferred use:
#   find_package(MOAB REQUIRED)
#   target_link_libraries(myapp PRIVATE MOAB::MOAB)
# MOAB::MOAB (and the plain MOAB target) carry MOAB's include directories,
# those of the TPLs it was built with, the compile definitions its headers
# need, and its link dependencies. The same targets and variables are
# provided by the MOABConfig.cmake of an autotools-built MOAB.
#
# This file also defines the following variables:
# MOAB_FOUND        - boolean indicating that MOAB is found
# MOAB_VERSION      - version of MOAB
# MOAB_INCLUDE_DIRS - include directories from which to pick up MOAB includes (MOAB's and its TPLs')
# MOAB_DEFINITIONS  - compile definitions MOAB's headers need (e.g. HAVE_TEMPEST_CONFIG_H)
# MOAB_LIBRARY_DIRS - directory holding libMOAB
# MOAB_LIBRARIES    - list of link items for MOAB and its dependencies; use this in target_link_libraries for MOAB-dependent targets
# MOAB_CXX, MOAB_CC, MOAB_F77, MOAB_FC - compilers used to compile MOAB
# MOAB_CXXFLAGS, MOAB_CCFLAGS, MOAB_FFLAGS, MOAB_FCFLAGS - compiler flags used to compile MOAB; possibly need to use these in add_definitions or CMAKE_<LANG>_FLAGS_<MODE> 

set(MOAB_VERSION @PACKAGE_VERSION@)

set(MOAB_CC "@CMAKE_C_COMPILER@")
set(MOAB_CXX "@CMAKE_CXX_COMPILER@")
set(MOAB_FC "@CMAKE_Fortran_COMPILER@")
set(MOAB_F77 "@CMAKE_Fortran_COMPILER@")
# Compiler flags used by MOAB
set(MOAB_CFLAGS "@CFLAGS@ @CPPFLAGS@")
set(MOAB_CXXFLAGS "@CXXFLAGS@ @CPPFLAGS@")
set(MOAB_FCFLAGS "@FFLAGS@")
set(MOAB_FFLAGS "@FFLAGS@")

set(MOAB_BUILT_SHARED @BUILD_SHARED_LIBS@)
set(MOAB_USE_MPI @MOAB_HAVE_MPI@)
set(MPI_DIR "@MPI_ROOT@")
set(MOAB_USE_HDF5 @MOAB_HAVE_HDF5@)
set(MOAB_USE_HDF5_PARALLEL @MOAB_HAVE_HDF5_PARALLEL@)
set(HDF5_DIR "@HDF5_DIR@")
set(MOAB_USE_NETCDF @MOAB_HAVE_NETCDF@)
set(NETCDF_DIR "@NETCDF_DIR@")
set(MOAB_USE_PNETCDF @MOAB_HAVE_PNETCDF@)
set(PNETCDF_DIR "@PNETCDF_DIR@")
set(MOAB_USE_METIS @MOAB_HAVE_METIS@)
set(METIS_DIR "@METIS_DIR@")
set(MOAB_USE_PARMETIS @MOAB_HAVE_PARMETIS@)
set(PARMETIS_DIR "@PARMETIS_DIR@")
set(MOAB_USE_ZOLTAN @MOAB_HAVE_ZOLTAN@)
set(ZOLTAN_DIR "@ZOLTAN_DIR@")
set(MOAB_USE_BLAS @MOAB_HAVE_BLAS@)
set(BLAS_LIBRARIES "@BLAS_LIBRARIES@")
set(MOAB_USE_LAPACK @MOAB_HAVE_LAPACK@)
set(LAPACK_LIBRARIES "@LAPACK_LIBRARIES@")
set(MOAB_USE_EIGEN @MOAB_HAVE_EIGEN3@)
set(EIGEN3_DIR "@EIGEN3_DIR@")
set(TEMPESTREMAP_DIR "@TEMPESTREMAP_DIR@")
set(MOAB_USE_TEMPESTREMAP @MOAB_HAVE_TEMPESTREMAP@)
set(MOAB_USE_MBCOUPLER @MOAB_HAVE_MBCOUPLER@)
set(MOAB_USE_SKBUILD @SKBUILD@)
set(MOAB_MESH_DIR "@CMAKE_SOURCE_DIR@/MeshFiles/unittest")

# Library and include defs
get_filename_component(MOAB_CMAKE_DIR "${CMAKE_CURRENT_LIST_FILE}" PATH)

include (${MOAB_CMAKE_DIR}/ResolveCompilerPaths.cmake)

# Everything MOAB was built with (CMake lists): TPL include dirs, the compile
# definitions MOAB's public headers need, and MOAB's link dependencies.
set(MOAB_PACKAGE_INCLUDES "@MOAB_TPL_INCLUDE_DIRS@")
set(MOAB_DEFINITIONS "@MOAB_TPL_DEFINITIONS@")
set(MOAB_PACKAGE_LIBS "@MOAB_TPL_LINK_LIBRARIES@")

# Target information
if(MOAB_USE_HDF5)
  if(EXISTS "@HDF5_DIR@/share/cmake/hdf5/hdf5-config.cmake")
    include(@HDF5_DIR@/share/cmake/hdf5/hdf5-config.cmake)
  endif()
endif()

if(MOAB_USE_SKBUILD)
  # Find the Python interpreter and ensure it's available.
  find_package(Python COMPONENTS Interpreter REQUIRED)

  # Function to run Python commands and validate their execution.
  function(run_python_command output_var command)
    execute_process(
      COMMAND ${Python_EXECUTABLE} -c "${command}"
      OUTPUT_VARIABLE ${output_var}
      OUTPUT_STRIP_TRAILING_WHITESPACE
      RESULT_VARIABLE result
      )
    # Check if the command was successful
    if(NOT result EQUAL 0)
      message(FATAL_ERROR "Failed to run Python command: ${command}")
    else()
      # Add the output variable to the parent scope
      set(${output_var} "${${output_var}}" PARENT_SCOPE)
    endif()
  endfunction()

  # Extract MOAB include paths, library paths, and extra libraries
  run_python_command(MOAB_INCLUDE_DIRS "import pymoab; print(pymoab.include_path[0])")
  run_python_command(MOAB_LIBRARY_DIRS "import pymoab; print(pymoab.lib_path[0])")
  run_python_command(MOAB_EXTRA_LIBRARIES "import pymoab; print(' '.join(pymoab.extra_lib))")

  # Check if the wheel was repaired using auditwheel or delocate
  if(MOAB_EXTRA_LIBRARIES)
    message(FATAL_ERROR
        "This build of MOAB is not supported. "
        "It appears that the wheel was repaired using tools like auditwheel or delocate, "
        "that modifies the shared libraries, which may cause problems.\n"
        "MOAB_EXTRA_LIBRARIES is not empty: ${MOAB_EXTRA_LIBRARIES}.\n"
        "To resolve this, please build MOAB from scratch. "
        "For more information, visit: https://bitbucket.org/fathomteam/moab\n"
      )
  endif()

  # Add MOAB targets
  file(TO_CMAKE_PATH "${MOAB_LIBRARY_DIRS}/cmake/MOAB/MOABTargets.cmake" MOAB_TARGETS_FILE)
  include(${MOAB_TARGETS_FILE})

  # Add the core library to the list of libraries
  set(MOAB_INCLUDE_DIRS ${MOAB_INCLUDE_DIRS} ${MOAB_PACKAGE_INCLUDES})
  set(MOAB_LIBRARIES MOAB ${MOAB_PACKAGE_LIBS})
else()
  if(NOT TARGET MOAB AND NOT MOAB_BINARY_DIR)
    include("${MOAB_CMAKE_DIR}/MOABTargets.cmake")
  endif()
  set(MOAB_LIBRARY_DIRS "@CMAKE_INSTALL_FULL_LIBDIR@")
  set(MOAB_INCLUDE_DIRS "@CMAKE_INSTALL_FULL_INCLUDEDIR@" ${MOAB_PACKAGE_INCLUDES})
  set(MOAB_LIBS "-lMOAB")
  # Give the installed libMOAB as a full path: CMake then adds a run path to it
  # for consumers, which it cannot do for "-L<dir> -lMOAB".
  set(_moab_lib "")
  foreach(_moab_cand libMOAB.so libMOAB.dylib libMOAB.a MOAB.lib)
    if(EXISTS "${MOAB_LIBRARY_DIRS}/${_moab_cand}")
      set(_moab_lib "${MOAB_LIBRARY_DIRS}/${_moab_cand}")
      break()
    endif()
  endforeach()
  if(_moab_lib)
    set(MOAB_LIBRARIES "${_moab_lib}" ${MOAB_PACKAGE_LIBS})
  else()
    set(MOAB_LIBRARIES "-L${MOAB_LIBRARY_DIRS}" ${MOAB_LIBS} ${MOAB_PACKAGE_LIBS})
  endif()
endif()

# The exported MOAB target carries its link dependencies; add the TPL include
# dirs and compile definitions its public headers need (once), and provide
# the namespaced MOAB::MOAB.
if(TARGET MOAB)
  get_property(_moab_iface_done TARGET MOAB PROPERTY MOAB_CONFIG_INTERFACE_DONE)
  if(NOT _moab_iface_done)
    set_property(TARGET MOAB APPEND PROPERTY INTERFACE_INCLUDE_DIRECTORIES ${MOAB_PACKAGE_INCLUDES})
    if(MOAB_DEFINITIONS)
      set_property(TARGET MOAB APPEND PROPERTY INTERFACE_COMPILE_DEFINITIONS ${MOAB_DEFINITIONS})
    endif()
    set_property(TARGET MOAB PROPERTY MOAB_CONFIG_INTERFACE_DONE TRUE)
  endif()
  if(NOT TARGET MOAB::MOAB)
    add_library(MOAB::MOAB INTERFACE IMPORTED)
    set_property(TARGET MOAB::MOAB PROPERTY INTERFACE_LINK_LIBRARIES MOAB)
  endif()
endif()

# Include standard argument handling for finding packages
include(FindPackageHandleStandardArgs)

# Validates that the necessary variables are set
find_package_handle_standard_args(MOAB
  REQUIRED_VARS MOAB_LIBRARIES MOAB_INCLUDE_DIRS
  VERSION_VAR MOAB_VERSION
  )
