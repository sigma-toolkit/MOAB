cmake_minimum_required( VERSION 3.20 )

set (CMAKE_CXX_STANDARD 14)
set (CMAKE_CXX_STANDARD_REQUIRED ON)

if (NOT WIN32)
  #This all breaks on windows.
  set (CMAKE_Fortran_COMPILER_INIT ${CMAKE_GENERATOR_FC})
  set (CMAKE_CXX_FLAGS_INIT "-fPIC -DPIC")
  #set (CMAKE_CXX_FLAGS_DEBUG_INIT "-O0 -g")
  #set (CMAKE_CXX_FLAGS_RELWITHDEBINFO_INIT "-O2 -g")
  #set (CMAKE_CXX_FLAGS_RELEASE_INIT "-O2 -DNDEBUG")
  set (CMAKE_C_FLAGS_INIT "-fPIC -DPIC")
  #set (CMAKE_C_FLAGS_DEBUG_INIT "-O0 -g")
  #set (CMAKE_C_FLAGS_RELWITHDEBINFO_INIT "-O2 -g")
  #set (CMAKE_C_FLAGS_RELEASE_INIT "-O2 -DNDEBUG")
  set (CMAKE_Fortran_FLAGS_INIT "-fPIC")
  #set (CMAKE_Fortran_FLAGS_DEBUG_INIT "-O0 -g")
  #set (CMAKE_Fortran_FLAGS_RELWITHDEBINFO_INIT "-O2 -g")
  #set (CMAKE_Fortran_FLAGS_RELEASE_INIT "-O2")
  set (CMAKE_SHARED_LIBRARY_LINK_C_FLAGS_INIT "")
  set (CMAKE_SHARED_LIBRARY_LINK_CXX_FLAGS_INIT "")
endif()

if (NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE "RelWithDebInfo" CACHE STRING "Choose the type of build, options are: Debug Release RelWithDebInfo MinSizeRel.")
endif()

project( MOAB 
         VERSION 5.7.0
         DESCRIPTION "Mesh-Oriented datABase (MOAB) library"
         LANGUAGES C CXX
       )

# Include standard CMake macros
include(GNUInstallDirs)
include(FeatureSummary)
include(ExternalData)
# Include local CMake macros
include(config/logging.cmake)
include(config/dist.cmake)
include(config/distcheck.cmake)
#include(config/release.cmake)

LOGGING_INITIALIZE()
#RELEASE_SETUP()

#Add our Cmake directory to the module search path
set(CMAKE_MODULE_PATH ${CMAKE_CURRENT_SOURCE_DIR}/config ${CMAKE_MODULE_PATH})
################################################################################
# Set up version info
################################################################################
set ( MOAB_VERSION_STRING "${CMAKE_PROJECT_VERSION}" )
set ( MOAB_VERSION_MAJOR  ${CMAKE_PROJECT_VERSION_MAJOR}  )
set ( MOAB_VERSION_MINOR  ${CMAKE_PROJECT_VERSION_MINOR}  )
set ( MOAB_VERSION_PATCH  ${CMAKE_PROJECT_VERSION_PATCH}  )

IF(CMAKE_VERSION VERSION_EQUAL "3.0.0" OR CMAKE_VERSION VERSION_GREATER "3.0.0")
  cmake_policy(SET CMP0003 NEW)
  cmake_policy(SET CMP0020 NEW)
  #cmake_policy(SET CMP0042 OLD)
ENDIF ()
if (NOT (CMAKE_VERSION VERSION_LESS "3.12.0"))
# Allow use of <PackageName>_ROOT as a cmake variable
  cmake_policy(SET CMP0074 NEW)
endif ()


set ( abs_srcdir   ${CMAKE_SOURCE_DIR} )
set ( abs_builddir ${PROJECT_BINARY_DIR} )

################################################################################
# Install Related Settings
################################################################################

get_filename_component( MOAB_ABSSRC_DIR2 moab.make.in REALPATH )
execute_process( COMMAND dirname ${MOAB_ABSSRC_DIR2}
  WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
  OUTPUT_VARIABLE MOAB_ABSSRC_DIR
  OUTPUT_STRIP_TRAILING_WHITESPACE
  )

## Set the directory where the binaries will be stored
set( EXECUTABLE_OUTPUT_PATH
  ${PROJECT_BINARY_DIR}/bin
  CACHE PATH
  "Directory where all executable will be stored"
)

## Set the directory where the libraries will be stored
set( LIBRARY_OUTPUT_PATH
  ${PROJECT_BINARY_DIR}/lib
  CACHE PATH
  "Directory where all the libraries will be stored"
)
mark_as_advanced(
  MOAB_ABSSRC_DIR
  EXECUTABLE_OUTPUT_PATH
  LIBRARY_OUTPUT_PATH)

include ( CheckIncludeFile )
include ( CheckFunctionExists )
include ( CheckTypeSize )

# Compiler defines... this should really be in a config file.
set( MOAB_DEFINES "" )
set( MOAB_INCLUDES "" )
set( MOAB_LIBRARIES "" )
set( MOAB_INSTALL_TARGETS "" )
set( MOAB_MESH_DIR        "${CMAKE_SOURCE_DIR}/MeshFiles/" )

# TODO: Need to update this to GNUInstallDirs
set(MOABDocLocation share/doc/moab)

include ( config/GenerateScript.cmake )
include ( config/ResolveCompilerPaths.cmake )

# Enable a package when the user points at it: ENABLE_<PKG> is turned on if
# <PKG>_DIR, <PKG>_ROOT or any of the extra variable names given (e.g. the
# Eigen3_DIR that find_package(Eigen3) itself reads) is set to a non-empty
# value. (An empty value, e.g. -DHDF5_DIR=$UNSET_VAR, no longer enables it.)
macro(AUTO_ENABLE_PACKAGE PACKAGE_NAME)
    foreach (_moab_hint ${PACKAGE_NAME}_DIR ${PACKAGE_NAME}_ROOT ${ARGN})
        if (DEFINED ${_moab_hint} AND NOT "${${_moab_hint}}" STREQUAL "")
            set(ENABLE_${PACKAGE_NAME} ON CACHE BOOL "Include ${PACKAGE_NAME} support in the build?" FORCE)
            message(STATUS "Enabling ${PACKAGE_NAME}: ${_moab_hint}=${${_moab_hint}}")
            break()
        endif()
    endforeach()
endmacro()

#################################################################################################
#                   Options that the user controls                                              #
#################################################################################################
option( BUILD_SHARED_LIBS   "Should shared or static libraries be created?"               ON  ) #
option( BUILD_DOCUMENTATION "Build Doxygen documentation"                                 OFF ) #
option( ENABLE_CPM          "Should build with C++/CMake Package Manager (CPM) support?"  OFF ) #
option( ENABLE_BLASLAPACK   "Use BLAS/LAPACK when found (required with TempestRemap)?"   ON  ) #
option( ENABLE_EIGEN       "Should require Eigen3 header-only library?"                  OFF ) #
option( DOWNLOAD_EIGEN     "Download Eigen 5.0.1 (with CPM) if no Eigen location is given?" OFF ) #
option( ENABLE_CGNS         "Should build with CGNS support?"                             OFF ) #
option( ENABLE_MPI          "Should MOAB be compiled with MPI support?"                   OFF ) #
option( ENABLE_HDF5         "Include HDF I/O interfaces in the build?"                    OFF ) #
option( ENABLE_NETCDF       "Include NetCDF (ExodusII) interfaces in the build?"          OFF ) #
option( ENABLE_PNETCDF      "Include PNetCDF interfaces in the build (Requires NetCDF) ?" OFF ) #
option( ENABLE_METIS        "Include Metis support for partitioning algorithms?"          OFF ) #
option( ENABLE_PARMETIS     "Include ParMetis support for partitioning algorithms?"       OFF ) #
option( ENABLE_ZOLTAN       "Include Zoltan support for partitioning algorithms?"         OFF ) #
option( ENABLE_TEMPESTREMAP "Should enable TempestRemap dependency?"                      OFF ) #
option( ENABLE_FORTRAN      "Should enable FORTRAN?"                                      ON  ) #
option( ENABLE_PYMOAB       "Build python interface to MOAB?"                             OFF ) #
option( ENABLE_TESTING      "Enable Testing"                                              ON  ) #
option( MOAB_BUILD_MBTEMPEST_TESTS  "Build mbtempest regression test suite (requires TempestRemap)" OFF ) #
option( MOAB_FORCE_32_BIT_HANDLES "Force MBEntityHandle to be 32 bits (uint32_t)"         OFF ) #
option( MOAB_FORCE_64_BIT_HANDLES "Force MBEntityHandle to be 64 bits (uint64_t)"         OFF ) #
#################################################################################################

add_feature_info(SharedLibs BUILD_SHARED_LIBS "Should shared or static libraries be created?")
add_feature_info(EnableFortran ENABLE_FORTRAN "Should FORTRAN support be enabled?")
add_feature_info(Doxygen DOXYGEN_FOUND "Doxygen documentation generator")

# Automatically enable a package when its location is given
auto_enable_package(MPI MPI_HOME)
auto_enable_package(HDF5)
auto_enable_package(NETCDF)
auto_enable_package(PNETCDF)
auto_enable_package(METIS)
auto_enable_package(PARMETIS)
auto_enable_package(ZOLTAN)
auto_enable_package(EIGEN Eigen3_DIR Eigen3_ROOT EIGEN3_DIR EIGEN3_ROOT EIGEN3_INCLUDE_DIR)
if (DOWNLOAD_EIGEN AND NOT ENABLE_EIGEN)
  message(STATUS "Enabling EIGEN: DOWNLOAD_EIGEN=ON")
  set(ENABLE_EIGEN ON CACHE BOOL "Should require Eigen3 header-only library?" FORCE)
endif()
auto_enable_package(TEMPESTREMAP)
# MOAB's TempestRemap interface requires Eigen3
if (ENABLE_TEMPESTREMAP AND NOT ENABLE_EIGEN)
  message(STATUS "Enabling EIGEN: required by TempestRemap")
  set(ENABLE_EIGEN ON CACHE BOOL "Should require Eigen3 header-only library?" FORCE)
endif()

find_package(PkgConfig QUIET)

mark_as_advanced(
  MOAB_FORCE_64_BIT_HANDLES
  MOAB_FORCE_32_BIT_HANDLES
)

if ( ENABLE_FORTRAN )
  include (${CMAKE_ROOT}/Modules/CMakeDetermineFortranCompiler.cmake)
else ()
  # If Fortran is disabled, then disable BLAS/LAPACK by default as well
  message(STATUS "Disabling BLAS/LAPACK discovery as Fortran has been disabled by user")
  set( ENABLE_BLASLAPACK OFF )
endif ()

# patch added to ensure libs have a full-path ID set on Mac
if(APPLE)
  option(CMAKE_MACOSX_RPATH "Use MacOSX RPATH" OFF)
  if(SKBUILD)
    set(CMAKE_MACOSX_RPATH ON)
  endif()
  message(STATUS "CMAKE_MACOSX_RPATH = ${CMAKE_MACOSX_RPATH}")
  if(NOT CMAKE_INSTALL_NAME_DIR AND NOT CMAKE_MACOSX_RPATH)
    set(CMAKE_INSTALL_NAME_DIR ${CMAKE_INSTALL_PREFIX}/lib)
  endif()
  message(STATUS "CMAKE_INSTALL_NAME_DIR = ${CMAKE_INSTALL_NAME_DIR}")
endif()

# Installed libraries and tools find libMOAB and the shared TPLs they were
# linked with at run time without LD_LIBRARY_PATH, as those of the autotools
# (libtool) build do. CMake leaves the compiler's implicit (system) library
# directories out. Not for Python wheels (scikit-build), which set relocatable
# rpaths of their own; values given on the command line win.
if(NOT SKBUILD)
  if(NOT DEFINED CMAKE_INSTALL_RPATH_USE_LINK_PATH)
    set(CMAKE_INSTALL_RPATH_USE_LINK_PATH ON)
  endif()
  if(BUILD_SHARED_LIBS AND NOT DEFINED CMAKE_INSTALL_RPATH)
    list(FIND CMAKE_PLATFORM_IMPLICIT_LINK_DIRECTORIES "${CMAKE_INSTALL_FULL_LIBDIR}" _moab_libdir_is_implicit)
    if(_moab_libdir_is_implicit EQUAL -1)
      set(CMAKE_INSTALL_RPATH "${CMAKE_INSTALL_FULL_LIBDIR}")
    endif()
  endif()
endif()

################################################################################
# Check for system include files
################################################################################
check_include_file( inttypes.h   MOAB_HAVE_INTTYPES_H )
check_include_file( stdint.h     MOAB_HAVE_STDINT_H )
check_include_file( stddef.h     MOAB_HAVE_STDDEF_H )
check_include_file( stdlib.h     MOAB_HAVE_STDLIB_H )
check_include_file( sys/types.h  MOAB_HAVE_SYS_TYPES_H )
set( HAVE_SYS_TYPES_H ${MOAB_HAVE_SYS_TYPES_H} )
set( HAVE_STDDEF_H    ${MOAB_HAVE_STDDEF_H} )
set( HAVE_STDINT_H    ${MOAB_HAVE_STDINT_H} )
set( HAVE_INTTYPES_H    ${MOAB_HAVE_INTTYPES_H} )
set( HAVE_STDLIB_H    ${MOAB_HAVE_STDLIB_H} )
check_include_file( memory.h     MOAB_HAVE_MEMORY_H )

# check endian-ness
if(CMAKE_CXX_BYTE_ORDER STREQUAL "BIG_ENDIAN")
  set(WORDS_BIGENDIAN TRUE)
elseif(CMAKE_CXX_BYTE_ORDER STREQUAL "LITTLE_ENDIAN")
  set(WORDS_BIGENDIAN FALSE)
else()
  set(WORDS_BIGENDIAN FALSE)
  message(WARNING "Endianness could not be determined.")
endif()

################################################################################
# Integer size Related Settings
################################################################################
if ( MOAB_FORCE_64_BIT_HANDLES AND MOAB_FORCE_32_BIT_HANDLES )
  message( FATAL_ERROR
      "You may not turn both MOAB_FORCE_64_BIT_HANDLES and MOAB_FORCE_32_BIT_HANDLES on. Turn one off to continue."
    )
endif ( MOAB_FORCE_64_BIT_HANDLES AND MOAB_FORCE_32_BIT_HANDLES )

if ( NOT MOAB_FORCE_64_BIT_HANDLES AND NOT MOAB_FORCE_32_BIT_HANDLES )
  if ( MOAB_HAVE_INTTYPES_H )
    set ( CMAKE_EXTRA_INCLUDE_FILES "${CMAKE_EXTRA_INCLUDE_FILES};inttypes.h" )
  endif ( MOAB_HAVE_INTTYPES_H )
  if ( MOAB_HAVE_STDLIB_H )
    set ( CMAKE_EXTRA_INCLUDE_FILES "${CMAKE_EXTRA_INCLUDE_FILES};stdlib.h" )
    #set ( CHECK_TYPE_SIZE_PREMAIN "${CHECK_TYPE_SIZE_PREMAIN}\n#include <stdlib.h>\n" )
  endif ( MOAB_HAVE_STDLIB_H )
  check_type_size(  size_t       MOAB_HAVE_SIZE_T )
  check_type_size(  ptrdiff_t    MOAB_HAVE_PTRDIFF_T )
  set ( HAVE_SIZE_T ${MOAB_HAVE_SIZE_T} )
  set ( HAVE_PTRDIFF_T ${MOAB_HAVE_PTRDIFF_T} )
endif ( NOT MOAB_FORCE_64_BIT_HANDLES AND NOT MOAB_FORCE_32_BIT_HANDLES )

################################################################################
# The remaining checks configure.ac makes, so that MOABConfig.h defines the
# same macros in both builds: SparseTag, VarLenTag, DebugOutput and Util.cpp
# select their implementation from them.
################################################################################
include(CheckFunctionExists)
include(CheckSymbolExists)
include(CheckCXXSourceCompiles)
foreach(_moab_hdr string.h strings.h unistd.h sys/stat.h sys/ioctl.h termios.h dlfcn.h stdio.h)
  string(TOUPPER "${_moab_hdr}" _moab_var)
  string(REGEX REPLACE "[/.]" "_" _moab_var "${_moab_var}")
  check_include_file(${_moab_hdr} MOAB_HAVE_${_moab_var})
endforeach()
set(MOAB_STDC_HEADERS 1)
foreach(_moab_fn vsnprintf vsprintf times cbrt clock)
  string(TOUPPER "${_moab_fn}" _moab_var)
  check_function_exists(${_moab_fn} MOAB_HAVE_${_moab_var})
endforeach()
# isfinite is a macro (C) or a function template (C++), so test that it compiles
check_cxx_source_compiles("#include <cmath>\nint main() { return std::isfinite(1.0) ? 0 : 1; }" MOAB_HAVE_STDISFINITE)
check_cxx_source_compiles("#include <math.h>\nint main() { return isfinite(1.0) ? 0 : 1; }" MOAB_HAVE_ISFINITE)
check_symbol_exists(finite "math.h" MOAB_HAVE_FINITE)
# C++14 is required, so its containers and template specializations are there
set(MOAB_HAVE_CXX14 1)
set(MOAB_HAVE_UNORDERED_MAP unordered_map)
set(MOAB_HAVE_UNORDERED_SET unordered_set)
set(MOAB_UNORDERED_MAP_NS std)
set(MOAB_TEMPLATE_SPECIALIZATION 1)
set(MOAB_TEMPLATE_FUNC_SPECIALIZATION 1)
include(CheckTypeSize)
check_type_size("void*" MOAB_SIZEOF_VOID_P)

################################################################################
# Find packages
################################################################################

set(CMAKE_THREAD_PREFER_PTHREAD TRUE)
set(THREADS_PREFER_PTHREAD_FLAG TRUE)
find_package(Threads REQUIRED)
if (CMAKE_USE_PTHREADS_INIT)
  set(MOAB_HAVE_PTHREAD 1)
endif ()

include(config/CMakeLibraryFuncs.cmake)
include(GenerateExportHeader)
if (BUILD_SHARED_LIBS)
  if (WIN32)
    add_definitions(/DMOAB_DLL)
    if (NOT DEFINED CMAKE_WINDOWS_EXPORT_ALL_SYMBOLS)
# https://cmake.org/cmake/help/v3.4/prop_tgt/WINDOWS_EXPORT_ALL_SYMBOLS.html
# Export all symbols
      set(CMAKE_WINDOWS_EXPORT_ALL_SYMBOLS TRUE)
      set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} /D_USE_MATH_DEFINES")
    endif ()
  else ()
    # add_definitions(-DMOAB_DLL) # Not needed?
  endif ()
endif ()


# Macro to automatically enable a package if its directory variable is set
macro(SET_VARS_IF_FOUND PACKAGE_NAME PACKAGE_TYPE PRINT_NAME DESCRIPTION PACKAGE_INCLUDES PACKAGE_LIBRARIES)
    if ( ${PACKAGE_NAME}_FOUND )
      set (MOAB_HAVE_${PACKAGE_NAME} ON CACHE INTERNAL "Found necessary ${PACKAGE_NAME} components. Configure MOAB with it.")

      # print some Metis configuration details
      message (STATUS "   ${PRINT_NAME} Configuration ::")
      if (DEFINED ${PACKAGE_NAME}_DIR AND NOT "${${PACKAGE_NAME}_DIR}" STREQUAL "")
        message (STATUS "        Directory : ${${PACKAGE_NAME}_DIR}")
      endif (DEFINED ${PACKAGE_NAME}_DIR AND NOT "${${PACKAGE_NAME}_DIR}" STREQUAL "")
      if (DEFINED ${PACKAGE_INCLUDES} AND NOT "${${PACKAGE_INCLUDES}}" STREQUAL "")
        message (STATUS "        Includes  : ${${PACKAGE_INCLUDES}}")
        include_directories( ${${PACKAGE_INCLUDES}} )
        #RESOLVE_INCLUDES(_tmp_resolved_pkgincs "${${PACKAGE_INCLUDES}}")
        set(MOAB_INCLUDES ${MOAB_INCLUDES} "${${PACKAGE_INCLUDES}}")
        #list( APPEND MOAB_INCLUDES "${_tmp_resolved_pkgincs}" )
      endif (DEFINED ${PACKAGE_INCLUDES} AND NOT "${${PACKAGE_INCLUDES}}" STREQUAL "")
      if (DEFINED ${PACKAGE_LIBRARIES} AND NOT "${${PACKAGE_LIBRARIES}}" STREQUAL "")
        message (STATUS "        Libraries : ${${PACKAGE_LIBRARIES}}")
        RESOLVE_LIBRARIES(_tmp_resolved_pkglibs "${${PACKAGE_LIBRARIES}}")
        # Prepend resolved libraries without quoting to avoid creating
        # a single list element with embedded semicolons
        set( MOAB_LIBRARIES ${_tmp_resolved_pkglibs} ${MOAB_LIBRARIES} )
      endif (DEFINED ${PACKAGE_LIBRARIES} AND NOT "${${PACKAGE_LIBRARIES}}" STREQUAL "")

      set_package_properties(${PACKAGE_NAME} PROPERTIES
                        TYPE ${PACKAGE_TYPE}
                        PURPOSE ${DESCRIPTION})

    else ( ${PACKAGE_NAME}_FOUND )
      set (MOAB_HAVE_${PACKAGE_NAME} OFF CACHE INTERNAL "Did not find necessary ${PACKAGE_NAME} components. Configure MOAB without it.")
    endif ( ${PACKAGE_NAME}_FOUND )
endmacro()

# ---- TPL Dependencies ----
if (ENABLE_CPM)
  set(FETCHCONTENT_BASE_DIR "${PROJECT_BINARY_DIR}/sandbox")
  file(MAKE_DIRECTORY ${FETCHCONTENT_BASE_DIR})
  set(CPM_SOURCE_CACHE "${PROJECT_BINARY_DIR}/sandbox/archives")
  file(MAKE_DIRECTORY ${CPM_SOURCE_CACHE})
  include(config/CPM.cmake)

  CPMAddPackage("gh:fmtlib/fmt#7.1.3")
endif (ENABLE_CPM)
# ---------------------------

# Check for BLAS and LAPACK availability
if ( ENABLE_BLASLAPACK  )

  # MOAB itself only uses BLAS/LAPACK when they are available (as the autotools
  # build does), but TempestRemap needs LAPACK at link time, so require them
  # only when TempestRemap is enabled.
  if (ENABLE_TEMPESTREMAP)
    set(_moab_blaslapack_required REQUIRED)
  else ()
    set(_moab_blaslapack_required)
  endif ()

  # Find BLAS
  FIND_PACKAGE(BLAS ${_moab_blaslapack_required})
  SET_VARS_IF_FOUND(BLAS RECOMMENDED "BLAS library" "Native BLAS implementations" BLAS_INCLUDES BLAS_LIBRARIES )

  # Find LAPACK
  FIND_PACKAGE(LAPACK ${_moab_blaslapack_required})
  if (LAPACK_FOUND)
    set(ENABLE_FORTRAN ON)
  endif(LAPACK_FOUND)

  SET_VARS_IF_FOUND(LAPACK RECOMMENDED "LAPACK library" "Native LAPACK implementations" LAPACK_INCLUDES LAPACK_LIBRARIES )
  if (BLAS_FOUND AND LAPACK_FOUND)
    list(APPEND MOAB_LIBS ${LAPACK_LIBRARIES} ${BLAS_LIBRARIES})
  else ()
    message(STATUS "BLAS/LAPACK not found; building MOAB without them (set BLA_VENDOR or CMAKE_PREFIX_PATH to use one)")
    # FindBLAS/FindLAPACK set these to FALSE when nothing is found; many targets and
    # MOABConfig.cmake use them directly, so clear them rather than link "-lFALSE".
    set(BLAS_LIBRARIES "")
    set(LAPACK_LIBRARIES "")
  endif ()

  LIST(APPEND LOGGING_WATCHED_VARIABLES
    BLAS_LIBRARIES
    LAPACK_LIBRARIES )

endif (ENABLE_BLASLAPACK)

# Check for Eigen3 availability
#
# Names used here:
#   ENABLE_EIGEN, DOWNLOAD_EIGEN    the options (as since 5.7.0)
#   Eigen3_DIR, Eigen3_ROOT         where to look: CMake's own find_package(Eigen3) inputs
#   EIGEN3_INCLUDE_DIR, EIGEN3_VERSION, EIGEN3_FOUND
#                                   what was found; EIGEN3 is the prefix MOAB_HAVE_EIGEN3 and
#                                   the source-level guards use
# EIGEN_DIR, EIGEN_ROOT, EIGEN3_DIR and EIGEN3_ROOT (cache or environment) are older spellings
# of Eigen3_ROOT and are only translated to it below.
if ( ENABLE_EIGEN )

  if (NOT Eigen3_ROOT AND NOT Eigen3_DIR)
    foreach (_moab_alias EIGEN3_ROOT EIGEN3_DIR EIGEN_ROOT EIGEN_DIR)
      if (${_moab_alias})
        set(_moab_eigen_root "${${_moab_alias}}")
      elseif (DEFINED ENV{${_moab_alias}} AND NOT "$ENV{${_moab_alias}}" STREQUAL "")
        set(_moab_eigen_root "$ENV{${_moab_alias}}")
      endif ()
      if (_moab_eigen_root)
        message(STATUS "Eigen: using ${_moab_alias}=${_moab_eigen_root} as Eigen3_ROOT (${_moab_alias} is deprecated)")
        set(Eigen3_ROOT "${_moab_eigen_root}")
        break()
      endif ()
    endforeach ()
  endif ()

  if ( DOWNLOAD_EIGEN AND NOT Eigen3_ROOT AND NOT Eigen3_DIR AND NOT EIGEN3_INCLUDE_DIR )
    # Eigen is header-only: fetch the release and use its source tree as the include directory.
    # 5.0.x is the last Eigen series that supports C++14 (https://libeigen.gitlab.io/releases/5.0/);
    # the archive is the source asset of the 5.0.1 release on GitLab.
    if (NOT COMMAND CPMAddPackage)
      set(CPM_SOURCE_CACHE "${PROJECT_BINARY_DIR}/sandbox/archives" CACHE PATH "CPM download cache")
      include(config/CPM.cmake)
    endif ()
    CPMAddPackage(
      NAME Eigen3
      VERSION 5.0.1
      URL https://gitlab.com/libeigen/eigen/-/archive/5.0.1/eigen-5.0.1.tar.gz
      URL_HASH SHA256=e9c326dc8c05cd1e044c71f30f1b2e34a6161a3b6ecf445d56b53ff1669e3dec
      DOWNLOAD_ONLY YES   # Eigen's own CMakeLists.txt is not meant for add_subdirectory()
    )
    set(EIGEN3_INCLUDE_DIR "${Eigen3_SOURCE_DIR}" CACHE PATH "Eigen3 include directory" FORCE)
  endif ()

  # Prefer the Eigen3Config.cmake an Eigen install provides. Ask for no version:
  # Eigen's version file accepts only the same major version, so "3.4" would
  # reject Eigen 5 (semantic versioning since 5.0). The minimum, 3.4, is checked
  # below. A given Eigen3_ROOT is searched alone, so an Eigen3Config.cmake
  # elsewhere (e.g. in the user package registry) cannot win over it; the header
  # search below covers header-only trees there.
  if (NOT EIGEN3_INCLUDE_DIR)
    if (Eigen3_ROOT AND NOT Eigen3_DIR)
      find_package(Eigen3 NO_MODULE QUIET HINTS ${Eigen3_ROOT}
                   PATH_SUFFIXES share/eigen3/cmake lib/cmake/eigen3 cmake NO_DEFAULT_PATH)
    else ()
      find_package(Eigen3 NO_MODULE QUIET)
    endif ()
  endif ()

  if (Eigen3_FOUND)
    get_target_property(EIGEN3_INCLUDE_DIR Eigen3::Eigen INTERFACE_INCLUDE_DIRECTORIES)
    set(EIGEN3_VERSION "${Eigen3_VERSION}")
  else ()
    # Header-only trees without CMake package files (a copied include/eigen3, a
    # distro package, the DOWNLOAD_EIGEN source tree): find Eigen/Dense and read
    # the version from the headers.
    if (Eigen3_ROOT OR Eigen3_DIR)
      set(_moab_eigen_scope NO_DEFAULT_PATH)   # a given location is not second-guessed
    endif ()
    find_path(EIGEN3_INCLUDE_DIR NAMES Eigen/Dense
      HINTS ${Eigen3_ROOT} ${Eigen3_DIR}
      PATH_SUFFIXES include/eigen3 eigen3 include ${_moab_eigen_scope})
    # Eigen 3.x keeps its version in Macros.h (3.<MAJOR>.<MINOR>); Eigen 5 and
    # later in Eigen/Version (<MAJOR>.<MINOR>.<PATCH>, WORLD stays 3).
    set(_moab_eigen_vfile "${EIGEN3_INCLUDE_DIR}/Eigen/Version")
    if (NOT EXISTS "${_moab_eigen_vfile}")
      set(_moab_eigen_vfile "${EIGEN3_INCLUDE_DIR}/Eigen/src/Core/util/Macros.h")
    endif ()
    if (NOT EIGEN3_INCLUDE_DIR OR NOT EXISTS "${_moab_eigen_vfile}")
      message(FATAL_ERROR "ENABLE_EIGEN is on but Eigen was not found: set Eigen3_DIR to the directory holding "
                          "Eigen3Config.cmake, Eigen3_ROOT to an Eigen install prefix or include directory, "
                          "or DOWNLOAD_EIGEN=ON")
    endif ()
    file(STRINGS "${_moab_eigen_vfile}" _moab_eigen_ver
         REGEX "#define[ \t]+EIGEN_(WORLD|MAJOR|MINOR|PATCH)_VERSION[ \t]+[0-9]+")
    string(REGEX REPLACE ".*EIGEN_WORLD_VERSION[ \t]+([0-9]+).*" "\\1" _moab_ew "${_moab_eigen_ver}")
    string(REGEX REPLACE ".*EIGEN_MAJOR_VERSION[ \t]+([0-9]+).*" "\\1" _moab_em "${_moab_eigen_ver}")
    string(REGEX REPLACE ".*EIGEN_MINOR_VERSION[ \t]+([0-9]+).*" "\\1" _moab_en "${_moab_eigen_ver}")
    if (_moab_em GREATER_EQUAL 5)
      string(REGEX REPLACE ".*EIGEN_PATCH_VERSION[ \t]+([0-9]+).*" "\\1" _moab_ep "${_moab_eigen_ver}")
      set(EIGEN3_VERSION "${_moab_em}.${_moab_en}.${_moab_ep}")
    else ()
      set(EIGEN3_VERSION "${_moab_ew}.${_moab_em}.${_moab_en}")
    endif ()
    if (NOT TARGET Eigen3::Eigen)
      add_library(Eigen3::Eigen INTERFACE IMPORTED)
      set_target_properties(Eigen3::Eigen PROPERTIES INTERFACE_INCLUDE_DIRECTORIES "${EIGEN3_INCLUDE_DIR}")
    endif ()
  endif ()
  if (EIGEN3_VERSION VERSION_LESS 3.4)
    message(FATAL_ERROR "Eigen ${EIGEN3_VERSION} at ${EIGEN3_INCLUDE_DIR}: MOAB needs Eigen 3.4 or newer")
  endif ()
  if (EIGEN3_VERSION VERSION_GREATER_EQUAL 5.1 AND CMAKE_CXX_STANDARD LESS 17)
    message(WARNING "Eigen ${EIGEN3_VERSION} at ${EIGEN3_INCLUDE_DIR}: Eigen releases after 5.0 require C++17, "
                    "but MOAB is compiled as C++${CMAKE_CXX_STANDARD}; use Eigen 3.4 or 5.0")
  endif ()
  set(EIGEN3_FOUND TRUE)

  message(STATUS "Found Eigen ${EIGEN3_VERSION}: ${EIGEN3_INCLUDE_DIR}")
  # Use the upper-case package name so the macro defines MOAB_HAVE_EIGEN3,
  # the symbol the config header and all source-level guards test for.
  SET_VARS_IF_FOUND(EIGEN3 RECOMMENDED "Eigen3" "Eigen3 headers as supplement to BLAS/LAPACK implementations" EIGEN3_INCLUDE_DIR EIGEN3_LIBRARIES )

  LIST(APPEND LOGGING_WATCHED_VARIABLES
    EIGEN3_INCLUDE_DIR )

endif ( ENABLE_EIGEN )

# Check for Fortran language support
if ( ENABLE_FORTRAN )
  enable_language(Fortran)

  # Include CMake's Fortran mangling evaluation macros
  include(FortranCInterface)

  if ("${FortranCInterface_GLOBAL_CASE}" MATCHES "UPPER")
    set(FC_CASE "NAME")
  else ("${FortranCInterface_GLOBAL_CASE}" MATCHES "UPPER")
    set(FC_CASE "name")
  endif ("${FortranCInterface_GLOBAL_CASE}" MATCHES "UPPER")
  if (NOT "${FortranCInterface_GLOBAL_SUFFIX}" STREQUAL "")
    set(FortranCInterface_GLOBAL_SUFFIX "## ${FortranCInterface_GLOBAL_SUFFIX}")
  endif (NOT "${FortranCInterface_GLOBAL_SUFFIX}" STREQUAL "")
  if (NOT "${FortranCInterface_GLOBAL__SUFFIX}" STREQUAL "")
    set(FortranCInterface_GLOBAL__SUFFIX "## ${FortranCInterface_GLOBAL__SUFFIX}")
  endif (NOT "${FortranCInterface_GLOBAL__SUFFIX}" STREQUAL "")

  set(MOAB_F77_FUNC  "${FortranCInterface_GLOBAL_PREFIX} ${FC_CASE} ${FortranCInterface_GLOBAL_SUFFIX}")
  set(MOAB_F77_FUNC_ "${FortranCInterface_GLOBAL__PREFIX} ${FC_CASE} ${FortranCInterface_GLOBAL__SUFFIX}")
  set(MOAB_FC_FUNC   "${FortranCInterface_GLOBAL_PREFIX} ${FC_CASE} ${FortranCInterface_GLOBAL_SUFFIX}")
  set(MOAB_FC_FUNC_  "${FortranCInterface_GLOBAL__PREFIX} ${FC_CASE} ${FortranCInterface_GLOBAL__SUFFIX}")
endif ( ENABLE_FORTRAN )

# Check for MPI compiler support and set the necessary flags
if ( ENABLE_MPI )
  set (MPI_C_COMPILER ${CC} )
  set (MPI_CXX_COMPILER ${CXX} )
  set (MPI_Fortran_COMPILER ${FC} )
  find_package( MPI REQUIRED )
  if ( MPI_FOUND )

    set(MOAB_DEFINES "${MOAB_DEFINES} -DUSE_MPI" )
    set(CMAKE_CXX_COMPILE_FLAGS "${CMAKE_CXX_COMPILE_FLAGS} ${MPI_CXX_COMPILE_OPTIONS}")
    set(CMAKE_CXX_LINK_FLAGS "${CMAKE_CXX_LINK_FLAGS} ${MPI_CXX_LINK_FLAGS}")
    # find_package(MPI) sets MPI_LIBARY, 
    set(MPI_LIBRARIES ${MPI_CXX_LIBRARIES} )
    set(MPI_INCLUDES ${MPI_CXX_HEADER_DIR} ${MPI_CXX_ADDITIONAL_INCLUDE_DIRS} )
    if ( ENABLE_FORTRAN )
      set(MPI_INCLUDES ${MPI_INCLUDES} ${MPI_Fortran_MODULE_DIR} )
    endif ( ENABLE_FORTRAN )

    # Print some MPI configuration details
    SET_VARS_IF_FOUND(MPI RECOMMENDED "MPI" "MPI library to enable node-level parallelism" MPI_INCLUDES MPI_LIBRARIES )
    # Print more MPI flags and variables
    foreach (var MPI_C_COMPILER MPI_CXX_COMPILER MPI_Fortran_COMPILER MPIEXEC_EXECUTABLE MPIEXEC_NUMPROC_FLAG MPI_INCLUDES MPI_LIBRARIES )
      message (STATUS "        ${var}   : ${${var}}")
    endforeach ()

    LIST(APPEND LOGGING_WATCHED_VARIABLES
      MPI_DIR
      MPI_C_COMPILER
      MPI_CXX_COMPILER
      MPI_Fortran_COMPILER
      MPIEXEC_EXECUTABLE
      MPIEXEC_NUMPROC_FLAG
      MPIEXEC_MAX_NUMPROCS )

  endif ( MPI_FOUND )
endif ( ENABLE_MPI )

function(dump_cmake_variables)
    get_cmake_property(_variableNames VARIABLES)
    list (SORT _variableNames)
    foreach (_variableName ${_variableNames})
        if (ARGV0)
            unset(MATCHED)
            string(REGEX MATCH ${ARGV0} MATCHED ${_variableName})
            if (NOT MATCHED)
                continue()
            endif()
        endif()
        message(STATUS "${_variableName}=${${_variableName}}")
    endforeach()
endfunction()

include (config/CheckCompilerFlags.cmake)
message("CMAKE_CXX_FLAGS: ${CMAKE_CXX_FLAGS}")
message("CMAKE_C_FLAGS: ${CMAKE_C_FLAGS}")
message("CMAKE_Fortran_FLAGS: ${CMAKE_Fortran_FLAGS}")
message("MOAB_CXX_FLAGS: ${MOAB_CXX_FLAGS}")

# Check for HDF5 availability
if (HDF5_ROOT)
  set (HDF5_DIR "${HDF5_ROOT}" CACHE PATH "Path to search for HDF5 header and library files")
else (HDF5_ROOT)
  if (HDF5_DIR)
    set (HDF5_ROOT "${HDF5_DIR}" CACHE PATH "Path to search for HDF5 header and library files")
  endif (HDF5_DIR)
endif (HDF5_ROOT)

set (MOAB_HAVE_HDF5_PARALLEL OFF CACHE INTERNAL "Found necessary parallel HDF5 components. Configure MOAB with it." )
if ( ENABLE_HDF5 )
  if ( MOAB_HAVE_MPI )
    set(HDF5_PREFER_PARALLEL true)
  endif( MOAB_HAVE_MPI )
  set(HDF5_FIND_DEBUG true)

  # Use the h5cc/h5pcc wrappers rather than hdf5-config.cmake: with the config
  # file, HDF5_LIBRARIES holds imported targets (hdf5-shared, ...) that end up in
  # MOAB's exported link interface but that MOABConfig.cmake cannot define for
  # downstream projects. Set HDF5_NO_FIND_PACKAGE_CONFIG_FILE=OFF to override.
  if (NOT DEFINED HDF5_NO_FIND_PACKAGE_CONFIG_FILE)
    set(HDF5_NO_FIND_PACKAGE_CONFIG_FILE ON)
  endif()
  # Call CMake-native FindHDF5 module and specify the components to check
  find_package( HDF5 REQUIRED COMPONENTS C HL )
  # A wrapper's -I flags include whatever CPPFLAGS HDF5 itself was built with;
  # keep only directories that hold HDF5 headers, since MOAB exports them.
  set(_moab_hdf5_incs "")
  foreach(_moab_dir IN LISTS HDF5_INCLUDE_DIRS)
    if (EXISTS "${_moab_dir}/hdf5.h" OR EXISTS "${_moab_dir}/H5pubconf.h" OR EXISTS "${_moab_dir}/hdf5_hl.h")
      list(APPEND _moab_hdf5_incs "${_moab_dir}")
    endif()
  endforeach()
  if (_moab_hdf5_incs)
    list(REMOVE_DUPLICATES _moab_hdf5_incs)
    set(HDF5_INCLUDE_DIRS ${_moab_hdf5_incs})
  endif()

  if ( HDF5_FOUND )
    if ( HDF5_IS_PARALLEL )
      set (MOAB_HAVE_HDF5_PARALLEL ON)
      if ( NOT MPI_FOUND )
        message( FATAL_ERROR
            "HDF5 was found with parallel support, but MPI was not found. Please provide MPI_DIR path and reconfigure."
          )
      endif ( NOT MPI_FOUND )
    endif ( HDF5_IS_PARALLEL )

    set(HDF5_LIBRARIES ${HDF5_C_HL_LIBRARIES} ${HDF5_C_LIBRARIES})

    # A shared HDF5 brings its own dependencies; only a static one (e.g. built
    # with the ROS3 driver) needs CURL on MOAB's link line.
    set(_moab_hdf5_static FALSE)
    foreach(_moab_lib IN LISTS HDF5_C_LIBRARIES)
      if (_moab_lib MATCHES "\\${CMAKE_STATIC_LIBRARY_SUFFIX}$")
        set(_moab_hdf5_static TRUE)
      endif()
    endforeach()
    if (_moab_hdf5_static)
      find_package( CURL )
      if ( CURL_FOUND )
        set( HDF5_LIBRARIES ${HDF5_LIBRARIES} ${CURL_LIBRARIES} )
      endif ( CURL_FOUND )
    endif()

    include_directories( src/io/mhdf/include )

    # Print some HDF5 configuration details
    SET_VARS_IF_FOUND(HDF5 RECOMMENDED "HDF5" "HDF5 library interfaces for MOAB native file format support" HDF5_INCLUDE_DIRS HDF5_LIBRARIES )
    message (STATUS "        Parallel  : ${HDF5_IS_PARALLEL}")

    LIST(APPEND LOGGING_WATCHED_VARIABLES
      HDF5_DIR
      HDF5_INCLUDE_DIRS
      HDF5_LIBRARIES )

  endif ( HDF5_FOUND )

endif ( ENABLE_HDF5 )

# Check for PNetCDF availability
if ( ENABLE_PNETCDF )
	find_package( PNETCDF REQUIRED )

  # Print some PNetCDF configuration details
  SET_VARS_IF_FOUND(PNETCDF RECOMMENDED "PNetCDF" "PNetCDF library interfaces for MOAB nc-file format support" PNETCDF_INCLUDES PNETCDF_LIBRARIES )

  if (MOAB_HAVE_PNETCDF)
    LIST(APPEND LOGGING_WATCHED_VARIABLES
      PNETCDF_DIR
      PNETCDF_INCLUDES
      PNETCDF_LIBRARIES )
  endif (MOAB_HAVE_PNETCDF)

endif ( ENABLE_PNETCDF )

# Check for NetCDF availability
if ( ENABLE_NETCDF )
  find_package( NETCDF REQUIRED )

  if (NETCDF_FOUND)
    set (MOAB_HAVE_NETCDF_H 1)
    # Check for parallel NetCDF I/O support:
    # MOAB_HAVE_NETCDFPAR requires NetCDF built with parallel HDF5 (nc-config --has-parallel4).
    # This is independent of PNetCDF — NETCDFPAR provides the netcdf_par.h / ParNcFile interface
    # used by TempestRemap for parallel SCRIP map file writes.
    if (ENABLE_MPI AND NETCDF_PARALLEL)
      set (MOAB_HAVE_NETCDFPAR 1)
      set (MOAB_HAVE_NETCDF_PAR_H 1)
      message(STATUS "NetCDF parallel I/O enabled (HDF5 parallel support detected)")
    endif ()
    LIST(APPEND LOGGING_WATCHED_VARIABLES
      NETCDF_DIR
      NETCDF_INCLUDES
      NETCDF_LIBRARIES )
  endif (NETCDF_FOUND)

  # Print some NetCDF configuration details
  SET_VARS_IF_FOUND(NETCDF RECOMMENDED "NetCDF" "NetCDF library interfaces for MOAB ExodusII file format support" NETCDF_INCLUDES NETCDF_LIBRARIES )

endif ( ENABLE_NETCDF )

# Check for Metis partitioner availability
if ( ENABLE_METIS )
  find_package( METIS REQUIRED )

  # Print some Metis configuration details
  SET_VARS_IF_FOUND(METIS RECOMMENDED "Metis" "Metis library interfaces for MOAB offline (serial) mesh partitioning support" METIS_INCLUDES METIS_LIBRARIES )

  if (MOAB_HAVE_METIS)
    LIST(APPEND LOGGING_WATCHED_VARIABLES
      METIS_DIR
      METIS_INCLUDES
      METIS_LIBRARIES )
  endif (MOAB_HAVE_METIS)
endif (ENABLE_METIS )

# Check for ParMetis partitioner availability
if ( ENABLE_PARMETIS AND METIS_FOUND )
  find_package( PARMETIS REQUIRED )

  # Print some ParMetis configuration details
  SET_VARS_IF_FOUND(PARMETIS OPTIONAL "ParMetis" "ParMetis library interfaces for MOAB offline and online parallel mesh partitioning support" PARMETIS_INCLUDES PARMETIS_LIBRARIES )

  if (MOAB_HAVE_PARMETIS)
    LIST(APPEND LOGGING_WATCHED_VARIABLES
      PARMETIS_DIR
      PARMETIS_INCLUDES
      PARMETIS_LIBRARIES )
  endif (MOAB_HAVE_PARMETIS)
endif ( ENABLE_PARMETIS AND METIS_FOUND )

# Check for Zoltan partitioner availability
if ( ENABLE_ZOLTAN )
  find_package( ZOLTAN REQUIRED )

  # Print some Zoltan configuration details
  SET_VARS_IF_FOUND(ZOLTAN RECOMMENDED "Zoltan" "Zoltan library interfaces for MOAB offline/online parallel mesh partitioning support" ZOLTAN_INCLUDES ZOLTAN_LIBRARIES )

  if (MOAB_HAVE_ZOLTAN)
    LIST(APPEND LOGGING_WATCHED_VARIABLES
      ZOLTAN_DIR
      ZOLTAN_INCLUDES
      ZOLTAN_LIBRARIES )
  endif (MOAB_HAVE_ZOLTAN)
endif (ENABLE_ZOLTAN )

# Check for TempestRemap availability if Eigen3 headers have been found already
if ( ENABLE_TEMPESTREMAP )
  if (NOT EIGEN3_FOUND)
    message("WARNING: TempestRemap cannot be configured without Eigen3 support for MOAB. Skipping...")
  else (NOT EIGEN3_FOUND)
    find_package( TEMPESTREMAP REQUIRED )

    # Print some TempestRemap configuration details
    SET_VARS_IF_FOUND(TEMPESTREMAP OPTIONAL "TempestRemap" "TempestRemap library interfaces for MOAB climate remapping support" TEMPESTREMAP_INCLUDES TEMPESTREMAP_LIBRARIES )

    if (MOAB_HAVE_TEMPESTREMAP)
      LIST(APPEND LOGGING_WATCHED_VARIABLES
        TEMPESTREMAP_DIR
        TEMPESTREMAP_INCLUDES
        TEMPESTREMAP_LIBRARIES )

      # Make sure the directory exists
      set(EXT_DATA_DIR "${CMAKE_BINARY_DIR}/sandbox/MeshFiles")
      set(EXT_E3SM_DATA_DIR "${CMAKE_BINARY_DIR}/sandbox/MeshFiles/e3sm")
      file(MAKE_DIRECTORY "${EXT_E3SM_DATA_DIR}")
      file(MAKE_DIRECTORY "${EXT_E3SM_DATA_DIR}/ne4pg2_o240")
      file(MAKE_DIRECTORY "${EXT_E3SM_DATA_DIR}/ne30pg2_r05_oECv3_ICG")
      # Quote the path into the macro. Unquoted, every path component is macro-expanded first,
      # and GCC predefines "linux" as 1, so a build directory such as moab-linux-full compiles
      # to moab-1-full and the tests look for meshes in a directory that does not exist.
      set(MOAB_DEFINES "${MOAB_DEFINES} -DEXT_DATA_DIR=\\\"${EXT_DATA_DIR}/\\\"")

      # file(DOWNLOAD url dest) truncates dest before it starts and, with no STATUS argument,
      # reports nothing when it fails -- so every reconfigure on a machine that cannot reach the
      # server replaced a good mesh with a 0-byte file and the tests reading it failed with no
      # hint as to why. (A reconfigure happens on any CMakeLists edit, so this fired often.)
      # Download to a side file, keep it only if the transfer succeeded and produced bytes, and
      # never touch an existing copy.
      function(moab_download_external_mesh url dest)
        if(EXISTS "${dest}")
          file(SIZE "${dest}" _sz)
          if(_sz GREATER 0)
            return()
          endif()
        endif()
        file(DOWNLOAD "${url}" "${dest}.part" STATUS _st)
        list(GET _st 0 _code)
        set(_sz 0)
        if(EXISTS "${dest}.part")
          file(SIZE "${dest}.part" _sz)
        endif()
        if(_code EQUAL 0 AND _sz GREATER 0)
          file(RENAME "${dest}.part" "${dest}")
        else()
          file(REMOVE "${dest}.part")
          # A leftover empty file from an earlier truncating download is worse than no file:
          # the reader fails somewhere inside HDF5 instead of saying the mesh is missing.
          if(EXISTS "${dest}")
            file(SIZE "${dest}" _existing)
            if(_existing EQUAL 0)
              file(REMOVE "${dest}")
            endif()
          endif()
          list(GET _st 1 _msg)
          get_filename_component(_name "${dest}" NAME)
          message(WARNING "Could not download ${_name} (${_msg}); tests that need it will fail. "
                          "Existing copies, if any, were left untouched.")
        endif()
      endfunction()

      # case: ne4pg2_o240
      moab_download_external_mesh(https://web.cels.anl.gov/projects/sigma/downloads/MeshFiles/e3sm/ne4pg2_o240/AtmPhys_pg2.h5m "${EXT_E3SM_DATA_DIR}/ne4pg2_o240/AtmPhys_pg2.h5m")
      moab_download_external_mesh(https://web.cels.anl.gov/projects/sigma/downloads/MeshFiles/e3sm/ne4pg2_o240/land_p8.h5m "${EXT_E3SM_DATA_DIR}/ne4pg2_o240/land_p8.h5m")
      moab_download_external_mesh(https://web.cels.anl.gov/projects/sigma/downloads/MeshFiles/e3sm/ne4pg2_o240/ne4pg2_p8.h5m "${EXT_E3SM_DATA_DIR}/ne4pg2_o240/ne4pg2_p8.h5m")

      # case: ne30pg2_r05_oECv3_ICG
      moab_download_external_mesh(https://web.cels.anl.gov/projects/sigma/downloads/MeshFiles/e3sm/ne30pg2_r05_oECv3_ICG/AtmPhys_01.h5m "${EXT_E3SM_DATA_DIR}/ne30pg2_r05_oECv3_ICG/AtmPhys_01.h5m")
      moab_download_external_mesh(https://web.cels.anl.gov/projects/sigma/downloads/MeshFiles/e3sm/ne30pg2_r05_oECv3_ICG/domain_clean_p16.h5m "${EXT_E3SM_DATA_DIR}/ne30pg2_r05_oECv3_ICG/domain_clean_p16.h5m")
      moab_download_external_mesh(https://web.cels.anl.gov/projects/sigma/downloads/MeshFiles/e3sm/ne30pg2_r05_oECv3_ICG/outCS30_pg2_p8.h5m "${EXT_E3SM_DATA_DIR}/ne30pg2_r05_oECv3_ICG/outCS30_pg2_p8.h5m")
      moab_download_external_mesh(https://web.cels.anl.gov/projects/sigma/downloads/MeshFiles/e3sm/ne30pg2_r05_oECv3_ICG/wholeMPAS.h5m "${EXT_E3SM_DATA_DIR}/ne30pg2_r05_oECv3_ICG/wholeMPAS.h5m")
    endif(MOAB_HAVE_TEMPESTREMAP)
  endif (NOT EIGEN3_FOUND)
endif( ENABLE_TEMPESTREMAP )

if (ENABLE_CGNS)
  set( MOABIO_LIBS ${MOABIO_LIBS} ${CGNS_LIBRARIES} )
  set (MOAB_HAVE_CGNS ON)
endif(ENABLE_CGNS)

set(tmp_libs ${MOAB_LIBRARIES})
string(REPLACE ";" " " tmp_libs "${MOAB_LIBRARIES}")
RESOLVE_LIBRARIES(MOAB_LIBRARIES "${tmp_libs}")
list (REVERSE MOAB_LIBRARIES)
list (REMOVE_DUPLICATES MOAB_LIBRARIES)
list (REVERSE MOAB_LIBRARIES)

# MOAB_INCLUDES collects bare directories; RESOLVE_INCLUDES parses "-I<dir>"
# tokens, so hand it a compile line (it used to get bare paths and always
# returned an empty list).
set(tmp_incs "")
foreach(_moab_inc IN LISTS MOAB_INCLUDES)
  if(_moab_inc MATCHES "^-I")
    string(APPEND tmp_incs " ${_moab_inc}")
  elseif(NOT _moab_inc STREQUAL "")
    string(APPEND tmp_incs " -I${_moab_inc}")
  endif()
endforeach()
RESOLVE_INCLUDES(MOAB_INCLUDES "${tmp_incs}")
if(MOAB_INCLUDES)
  list (REMOVE_DUPLICATES MOAB_INCLUDES)
endif()

# Strip our custom flags
string(STRIP "${CMAKE_EXE_LINKER_FLAGS} " CMAKE_EXE_LINKER_FLAGS)
string(STRIP "${MOAB_CXX_FLAGS} " MOAB_CXX_FLAGS)
string(STRIP "${MOAB_DEFINES} " MOAB_DEFINES)

###############################################################################
# Python Module Build
###############################################################################
if(SKBUILD OR ENABLE_PYMOAB)

  # Find necessary packages
  find_package(
      Python
      COMPONENTS Interpreter Development.Module NumPy
      REQUIRED
  )
  if(SKBUILD)
    # By default, scikit-build will install everything to ${SKBUILD_PLATLIB_DIR}/pymoab
    # Install include and bin directories to ${SKBUILD_PLATLIB_DIR}/pymoab/$SKBUILD_SUBDIR
    set(SKBUILD_SUBDIR core/)
    set(CMAKE_INSTALL_BINDIR ${SKBUILD_SUBDIR}${CMAKE_INSTALL_BINDIR})
    set(CMAKE_INSTALL_INCLUDEDIR ${SKBUILD_SUBDIR}${CMAKE_INSTALL_INCLUDEDIR})
    set(CMAKE_INSTALL_DATADIR ${SKBUILD_DATA_DIR}/${CMAKE_INSTALL_DATADIR})
    set(CMAKE_INSTALL_DOCDIR ${SKBUILD_DATA_DIR}/${CMAKE_INSTALL_DOCDIR})
    set(CMAKE_INSTALL_MANDIR ${SKBUILD_DATA_DIR}/${CMAKE_INSTALL_MANDIR})
    set(MOABDocLocation ${SKBUILD_DATA_DIR}/${MOABDocLocation})

    # Set the RPATH
    if(APPLE)
      set(PYMOAB_LIBRARY_RPATH "@loader_path")
      set(PYMOAB_PYTHON_MODULE_RPATH "@loader_path/${SKBUILD_SUBDIR}${CMAKE_INSTALL_LIBDIR}")
      set(PYMOAB_BINARY_RPATH "@loader_path/../${CMAKE_INSTALL_LIBDIR}")
    elseif(UNIX)
      set(PYMOAB_LIBRARY_RPATH "$ORIGIN")
      set(PYMOAB_PYTHON_MODULE_RPATH "$ORIGIN/${SKBUILD_SUBDIR}${CMAKE_INSTALL_LIBDIR}")
      set(PYMOAB_BINARY_RPATH "$ORIGIN/../${CMAKE_INSTALL_LIBDIR}")
    endif()

    # Add the pymoab subdirectory
    add_subdirectory(pymoab)
  else()
    # Get a list of all Python files in the pymoab directory
    file(GLOB PY_FILES "${CMAKE_SOURCE_DIR}/pymoab/*.py")
    file(GLOB PXD_FILES "${CMAKE_SOURCE_DIR}/pymoab/*.pxd")
    file(GLOB PYX_FILES "${CMAKE_SOURCE_DIR}/pymoab/*.pyx")

    # Set the PyMOAB prefix
    if (NOT PYMOAB_PREFIX)
        set(PYMOAB_PREFIX ${CMAKE_INSTALL_PREFIX})
    endif()

    # Show PyMOAB prefix
    message(STATUS "PyMOAB prefix: ${PYMOAB_PREFIX}")

    # Copy the Python files to the current binary directory
    file( COPY ${PY_FILES} ${PXD_FILES} ${PYX_FILES} DESTINATION ${CMAKE_BINARY_DIR}/pymoab)

    # Copy the pyproject.toml file to the binary directory
    file( COPY ${CMAKE_SOURCE_DIR}/deprecated/pymoab/pyproject.toml DESTINATION ${CMAKE_BINARY_DIR})

    # Configure the setup.py file
    configure_file(${CMAKE_SOURCE_DIR}/deprecated/pymoab/setup.py.cmake ${CMAKE_BINARY_DIR}/setup.py)

    # Install the PyMOAB package for testing
    add_custom_target(
      pymoab-test-install
      DEPENDS MOAB
    )
    add_custom_command(
      TARGET pymoab-test-install
      COMMAND ${Python_EXECUTABLE} -m pip install . --target ${CMAKE_BINARY_DIR}/Testing
      COMMENT "Installing PyMOAB package for testing..."
    )
    add_test(NAME pymoab_test COMMAND ${CMAKE_COMMAND} --build . --target pymoab-test-install)

    # Install the PyMOAB package
    install(CODE "execute_process(COMMAND ${Python_EXECUTABLE} -m pip install . --prefix ${PYMOAB_PREFIX})")

    # Print a deprecation warning
    message(WARNING "ENABLE_PYMOAB and PYMOAB_PREFIX is deprecated and will be removed in the next release. "
      "Consider installing PyMOAB via pip instead. "
      "See README.md for more information."
      )
  endif()
endif()

################################################################################
# Add Directories
################################################################################
# ctest banners (io / core / performance / general). Included before any directory that
# registers tests, so the helpers are visible in all of them.
include(config/TestBanners.cmake)

#turn on ctest if we want testing
if ( ENABLE_TESTING )
  # Auto-derive CTEST_SITE / CTEST_BUILD_NAME from the resolved feature
  # flags so each machine and configuration gets a stable, distinguishable
  # row on CDash.  Must run after all ENABLE_* / find_package() resolution.
  include(CTestBuildName)
  # include(CTest) implies enable_testing() and also generates
  # DartConfiguration.tcl in the build dir so `ctest -D Experimental` and
  # friends can submit to the CDash target defined in CTestConfig.cmake.
  # It must come before any add_subdirectory() that calls add_test()
  # (tools/mbcoupler does), or those tests are silently dropped.
  include(CTest)
endif()

add_subdirectory( src )
if (NOT WIN32 OR MSYS OR MINGW) # Need further work to prepare for windows
  add_subdirectory( tools )
endif ()
if ( ENABLE_TESTING )
  add_subdirectory( test )
endif()

###############################################################################
# Generate the MOABTargets.cmake file
###############################################################################
export(
  TARGETS ${MOAB_INSTALL_TARGETS}
  FILE "${PROJECT_BINARY_DIR}/MOABTargets.cmake"
  )
set(MOABTargetLocation ${SKBUILD_SUBDIR}${CMAKE_INSTALL_LIBDIR}/cmake/MOAB)
install(
  EXPORT MOABTargets
  DESTINATION ${MOABTargetLocation}
)

# For consistency with autoconf, create a "make check" equivalent to "ctest"
ADD_CUSTOM_TARGET( check COMMAND ctest DEPENDS )

################################
# PkgConfig
################################
find_package(PkgConfig QUIET)

# For consistency with autoconf, create "make dist" and "make distcheck" targets
# INCLUDE( CMakeDistCheck )
# DEFINE_DISTCHECK ( )
################################
# MakeDist
################################
# Enable 'dist and distcheck'.
# File adapted from http://ensc.de/cmake/FindMakeDist.cmake
#find_package(MakeDist)
# End 'enable dist and distcheck'


################################################################################
# Generate the MOABConfig.cmake file
################################################################################
set(CXX ${CMAKE_CXX_COMPILER})
set(CC ${CMAKE_C_COMPILER})
if (ENABLE_FORTRAN)
  set(F77 ${CMAKE_Fortran_COMPILER} )
  set(FC ${CMAKE_Fortran_COMPILER} )
  LIST(APPEND LOGGING_WATCHED_VARIABLES
    CMAKE_Fortran_COMPILER )
endif (ENABLE_FORTRAN)

# Flags handed to consumers through moab.make, MOAB.pc and MOABConfig.cmake: the
# optimization flags of this build type and the C++ standard MOAB's headers need
# (as the autotools build exports), not MOAB's own warning flags. The include
# flags of the TPLs (MOAB_CPPFLAGS) are added where those files are generated.
string(TOUPPER "${CMAKE_BUILD_TYPE}" _moab_cfg)
set(CXXFLAGS "${CMAKE_CXX_FLAGS_${_moab_cfg}} ${CMAKE_CXX${CMAKE_CXX_STANDARD}_STANDARD_COMPILE_OPTION}")
set(CFLAGS "${CMAKE_C_FLAGS_${_moab_cfg}}")
if (ENABLE_FORTRAN)
  set(FFLAGS "${CMAKE_Fortran_FLAGS_${_moab_cfg}}")
endif (ENABLE_FORTRAN)
string(STRIP "${CXXFLAGS}" CXXFLAGS)
string(STRIP "${CFLAGS}" CFLAGS)

LIST(APPEND LOGGING_WATCHED_VARIABLES
    MOAB_DEFINES
    MOAB_CXX_FLAGS
    MOAB_INCLUDES
    MOAB_LIBRARIES
    MOAB_INSTALL_TARGETS
    )

# CMake does not define uninstall target. Look at install manifest and remove
# all the files recursively.
CONFIGURE_FILE(
    "${CMAKE_CURRENT_SOURCE_DIR}/config/cmake_uninstall.cmake.in"
    "${CMAKE_CURRENT_BINARY_DIR}/cmake_uninstall.cmake"
    IMMEDIATE @ONLY
    )

## Find and use clang-format if available
find_program( CLANG_FORMAT_EXE NAMES "clang-format" DOC "Path to clang-format executable" )
if(CLANG_FORMAT_EXE)
	message(STATUS "clang-format found: ${CLANG_FORMAT_EXE}")
	set(DO_CLANG_FORMAT "${CLANG_FORMAT_EXE}" "-i -style=file")
endif()

# get all project files
file(GLOB_RECURSE MOAB_PROJECT_SOURCE_FILES
			RELATIVE ${CMAKE_CURRENT_SOURCE_DIR}
			LIST_DIRECTORIES false
			src/*.cpp src/*.c src/*.hpp
			tools/*.cpp tools/*.hpp
			test/*.cpp
			examples/*.cpp
		)

function(prepend var prefix)
  set(listVar "")
  foreach(f ${ARGN})
    list(APPEND listVar "${prefix}/${f}")
  endforeach()
  set(${var} "${listVar}" PARENT_SCOPE)
endfunction()

if(CLANG_FORMAT_EXE)
	prepend(FILES_TO_FORMAT ${CMAKE_CURRENT_SOURCE_DIR} ${MOAB_PROJECT_SOURCE_FILES})
	add_custom_target( clang-format-project-files COMMAND ${CLANG_FORMAT_EXE} -i -style=file ${FILES_TO_FORMAT} )
endif()

## Check for clang-tidy as well for performing pre-commit checks
find_program(CLANG_TIDY_EXE NAMES "clang-tidy" DOC "Path to clang-tidy executable")
if(CLANG_TIDY_EXE)
  message(STATUS "clang-tidy found: ${CLANG_TIDY_EXE}")
  SET(CMAKE_CXX_CLANG_TIDY ${CLANG_TIDY_EXE}
    -format-style=file
    -checks=clan*,mpi-*,port*,bug*,llvm-namespace-comment,perf*,modernize-deprecated-headers,modernize-avoid-bind,modernize-use-bool-literals,misc-noexcept-move-constructor,-readability-braces-around-statements,-misc-unused-parameters
    -header-filter="\"moab/*\""
    -fix -fix-errors
    -p=${CMAKE_CURRENT_BINARY_DIR} )

  find_program(RUN_CLANG_TIDY_BIN /usr/local/Cellar/llvm/10.0.0_3/share/clang/run-clang-tidy.py)
  find_program(RUN_CLANG_APPLY_REPLACEMENTS_BIN clang-apply-replacements PATH /usr/local/bin /usr/local/opt/llvm/bin)
  list(APPEND RUN_CLANG_TIDY_BIN_ARGS
        -clang-tidy-binary ${CLANG_TIDY_EXE}
        -clang-apply-replacements-binary ${RUN_CLANG_APPLY_REPLACEMENTS_BIN}
        -header-filter="\"moab/*\""
        -checks=clan*,mpi-*,port*,bug*,llvm-namespace-comment,perf*,modernize-deprecated-headers,modernize-avoid-bind,modernize-use-bool-literals,misc-noexcept-move-constructor,-readability-braces-around-statements,-misc-unused-parameters
        -fix
        )

	add_custom_target(
		tidy
		COMMAND ${RUN_CLANG_TIDY_BIN} ${RUN_CLANG_TIDY_BIN_ARGS}
		COMMENT "running clang tidy"
		)
	add_custom_target( clang-tidy-project-files COMMAND ${CMAKE_CXX_CLANG_TIDY} ${FILES_TO_FORMAT} )

endif(CLANG_TIDY_EXE)

# Generate the CMake input header file and then pass it through configuration
## execute_process( COMMAND cat MOABConfig.h.in COMMAND sed -e "s/#undef /#cmakedefine MOAB_/g"
#execute_process( COMMAND cat MOABConfig.h.in COMMAND sed -r "s/#undef ([A-Z].*)/#cmakedefine MOAB_\\1 @MOAB_\\1@/"
#  WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}/config
#  OUTPUT_FILE MOABConfig.cmake2.h.in
#  OUTPUT_STRIP_TRAILING_WHITESPACE
#  )
################################################################################
# What downstream consumers need, shared by moab.make, MOAB.pc and
# MOABConfig.cmake so that a CMake-built MOAB is consumed exactly like an
# autotools-built one: MOAB's own include/library dirs plus every TPL include
# dir, compile definition and library MOAB was built with. Lists for
# MOABConfig.cmake; space-separated flags for moab.make and MOAB.pc (CMake
# lists pasted into those files would be ';'-separated).
################################################################################
set(MOAB_TPL_INCLUDE_DIRS "")
foreach(_moab_dir IN LISTS MOAB_INCLUDES)
  if(_moab_dir AND IS_DIRECTORY "${_moab_dir}")
    list(APPEND MOAB_TPL_INCLUDE_DIRS "${_moab_dir}")
  endif()
endforeach()
if(MOAB_TPL_INCLUDE_DIRS)
  list(REMOVE_DUPLICATES MOAB_TPL_INCLUDE_DIRS)
endif()
set(MOAB_TPL_DEFINITIONS "")
if(MOAB_HAVE_TEMPESTREMAP)
  # TempestRemap's installed headers only expose their NetCDF API when
  # consumers define this (same as MOAB itself is compiled with).
  list(APPEND MOAB_TPL_DEFINITIONS HAVE_TEMPEST_CONFIG_H)
endif()
set(MOAB_TPL_LINK_LIBRARIES "")
foreach(_moab_lib IN LISTS MOAB_LIBRARIES)
  if(_moab_lib STREQUAL "" OR _moab_lib MATCHES "::" OR _moab_lib MATCHES "^\\$<")
    continue() # imported targets / generator expressions mean nothing to make
  elseif(_moab_lib MATCHES "^(.*)/([^/]+)\\.framework/?$")
    # A framework (e.g. Accelerate from FindLAPACK) is a directory: the linker needs -F/-framework
    list(APPEND MOAB_TPL_LINK_LIBRARIES "-F${CMAKE_MATCH_1}" "-framework ${CMAKE_MATCH_2}")
  elseif(_moab_lib MATCHES "^[-/]" OR _moab_lib MATCHES "^[A-Za-z]:")
    list(APPEND MOAB_TPL_LINK_LIBRARIES "${_moab_lib}")
  else()
    list(APPEND MOAB_TPL_LINK_LIBRARIES "-l${_moab_lib}")  # bare library name
  endif()
endforeach()
set(MOAB_TPL_INCLUDE_FLAGS "")
foreach(_moab_dir IN LISTS MOAB_TPL_INCLUDE_DIRS)
  string(APPEND MOAB_TPL_INCLUDE_FLAGS " -I${_moab_dir}")
endforeach()
foreach(_moab_def IN LISTS MOAB_TPL_DEFINITIONS)
  string(APPEND MOAB_TPL_INCLUDE_FLAGS " -D${_moab_def}")
endforeach()
string(STRIP "${MOAB_TPL_INCLUDE_FLAGS}" MOAB_TPL_INCLUDE_FLAGS)
set(CPPFLAGS "${MOAB_TPL_INCLUDE_FLAGS}")
list(JOIN MOAB_TPL_LINK_LIBRARIES " " MOAB_TPL_LINK_FLAGS)
# Feature flags in moab.make read yes/no, as in the autotools moab.make.
foreach(_moab_feat MPI HDF5 NETCDF PNETCDF TEMPESTREMAP METIS PARMETIS ZOLTAN)
  if(MOAB_HAVE_${_moab_feat})
    set(MOAB_MAKE_${_moab_feat}_ENABLED yes)
  else()
    set(MOAB_MAKE_${_moab_feat}_ENABLED no)
  endif()
endforeach()
if(ENABLE_FORTRAN)
  set(MOAB_MAKE_FORTRAN_ENABLED yes)
else()
  set(MOAB_MAKE_FORTRAN_ENABLED no)
endif()

CONFIGURE_FILE(config/MOABConfig.cmake.h.in "${PROJECT_BINARY_DIR}/src/moab/MOABConfig.h" @ONLY)
CONFIGURE_FILE(config/MOABConfig.cmake.cmake "${PROJECT_BINARY_DIR}/MOABConfig.cmake" @ONLY)
CONFIGURE_FILE(config/MOABConfigVersion.cmake.cmake "${PROJECT_BINARY_DIR}/MOABConfigVersion.cmake" @ONLY)
# moab.make twice: one for using MOAB from this build tree, one with the
# install locations for the installed copy.
if(BUILD_SHARED_LIBS AND NOT WIN32)
  set(MOAB_MAKE_RPATH "-Wl,-rpath,$(MOAB_LIBDIR)")   # a make reference, resolved by make
else()
  set(MOAB_MAKE_RPATH "")
endif()
set(MOAB_MAKE_LIBDIR "${PROJECT_BINARY_DIR}/lib")
set(MOAB_MAKE_INCLUDES "-I${PROJECT_SOURCE_DIR}/src -I${PROJECT_BINARY_DIR}/src -I${PROJECT_SOURCE_DIR}/src/oldinc -I${PROJECT_SOURCE_DIR}/src/verdict -I${PROJECT_SOURCE_DIR}/src/parallel -I${PROJECT_BINARY_DIR}/src/parallel -I${PROJECT_SOURCE_DIR}/src/LocalDiscretization -I${PROJECT_SOURCE_DIR}/src/RefineMesh")
CONFIGURE_FILE(moab.make.cmake "${PROJECT_BINARY_DIR}/lib/moab.make" @ONLY)
set(MOAB_MAKE_LIBDIR "${CMAKE_INSTALL_FULL_LIBDIR}")
set(MOAB_MAKE_INCLUDES "-I${CMAKE_INSTALL_FULL_INCLUDEDIR}")
CONFIGURE_FILE(moab.make.cmake "${PROJECT_BINARY_DIR}/install-files/moab.make" @ONLY)
CONFIGURE_FILE(config/MOAB.pc.cmake.in "${PROJECT_BINARY_DIR}/MOAB.pc" @ONLY)

# Install the CMake configuration files
set(MOABMakeLocation ${CMAKE_INSTALL_LIBDIR})
set(MOABConfigLocation ${CMAKE_INSTALL_LIBDIR}/cmake/MOAB)
set(MOABPKGCONFIG_LOCATION ${CMAKE_INSTALL_LIBDIR}/pkgconfig)

# Skip installing the make and pkgconfig files if SKBUILD is set
if(NOT SKBUILD)
  install(FILES "${PROJECT_BINARY_DIR}/install-files/moab.make"
    DESTINATION ${MOABMakeLocation}
    )
  install(FILES ${PROJECT_BINARY_DIR}/MOAB.pc
    DESTINATION ${MOABPKGCONFIG_LOCATION}
    )
else()
  set(MOABConfigLocation ${SKBUILD_DATA_DIR}/${MOABConfigLocation})
endif()

install(
  FILES "${PROJECT_BINARY_DIR}/MOABConfig.cmake" "${PROJECT_BINARY_DIR}/MOABConfigVersion.cmake"
  DESTINATION ${MOABConfigLocation}
  )
install(
  FILES "${PROJECT_SOURCE_DIR}/config/ResolveCompilerPaths.cmake"
  DESTINATION ${MOABConfigLocation}
  )

add_custom_target(uninstall
  COMMAND ${CMAKE_COMMAND} -P ${CMAKE_CURRENT_BINARY_DIR}/cmake_uninstall.cmake
  )

_moab_add_dist_targets()
DISTCHECK_SETUP()
# DISTCHECK_SETUP declines on a non-UNIX host and with the deprecated PyMOAB install.
if(TARGET distcheck)
  message(STATUS "MOAB: Configured 'distcheck' target")
endif()
###################
# INSTALL documentation and examples
####################

SET(MOAB_DOCS ${MOAB_DOCS}
  AUTHORS LICENSE README.md RELEASE_NOTES.md TODO.md
  CODE_OF_CONDUCT.md CONTRIBUTING.md FAQ.md
)
install(FILES ${MOAB_DOCS} DESTINATION ${MOABDocLocation})

CONFIGURE_FILE(examples/makefile.config.cmake "${PROJECT_BINARY_DIR}/share/examples/makefile.config" @ONLY)
install(FILES ${PROJECT_BINARY_DIR}/share/examples/makefile.config
  DESTINATION ${CMAKE_INSTALL_DATADIR}/examples)

SET(MOAB_EXAMPLES
  examples/makefile
  examples/makefile.config.in
  examples/makefile.config.cmake
  examples/CMakeLists.txt
  examples/cmake/CMakeLists.txt )
SET(MOAB_EXAMPLES ${MOAB_EXAMPLES}
  examples/beginner/README
  examples/beginner/makefile
  examples/beginner/mbex1.cpp
  examples/beginner/mbex2.cpp
  examples/beginner/mbex3.cpp
  examples/beginner/mbex4.cpp )
SET(MOAB_EXAMPLES ${MOAB_EXAMPLES}
  examples/basic/makefile
  examples/basic/DeleteEdges.cpp
  examples/basic/ErrorHandlingSimulation.cpp
  examples/basic/GetEntities.cpp
  examples/basic/HelloMOAB.cpp
  examples/basic/HelloParMOAB.cpp
  examples/basic/ReadPartFile.cpp
  examples/basic/ReadWriteTest.cpp
  examples/basic/SetsNTags.cpp
  examples/basic/StructuredMeshSimple.cpp
  examples/basic/TestErrorHandling.cpp
  examples/basic/TestErrorHandlingPar.cpp
  examples/basic/TestExodusII.cpp
  examples/basic/UniformRefinement.cpp )
SET(MOAB_EXAMPLES ${MOAB_EXAMPLES}
  examples/intermediate/makefile
  examples/intermediate/ComputeTriDual.cpp
  examples/intermediate/DirectAccessNoHoles.cpp
  examples/intermediate/DirectAccessWithHoles.cpp
  examples/intermediate/ExtractClose.cpp
  examples/intermediate/FixPolys.cpp
  examples/intermediate/LoadPartial.cpp
  examples/intermediate/PointInElementSearch.cpp
  examples/intermediate/QuadTriConv.cpp
  examples/intermediate/ReduceExchangeTags.cpp )
SET(MOAB_EXAMPLES ${MOAB_EXAMPLES}
  examples/advanced/makefile
  examples/advanced/CoupleMGen.cpp
  examples/advanced/CrystalRouterExample.cpp
  examples/advanced/ExtrudePoly.cpp
  examples/advanced/GenLargeMesh.cpp
  examples/advanced/LloydRelaxation.cpp
  examples/advanced/VisTags.cpp
  examples/advanced/smoothing/makefile
  examples/advanced/smoothing/LaplacianSmoother.cpp
  examples/advanced/smoothing/OptimizeMeshMesquite.cpp )
SET(MOAB_EXAMPLES ${MOAB_EXAMPLES}
  examples/fortran/makefile
  examples/fortran/DirectAccessNoHolesF90.F90
  examples/fortran/PushParMeshIntoMoabF90.F90
  examples/fortran/MigrateMesh.F90
  examples/fortran/spherecube.h5m )
SET(MOAB_EXAMPLES ${MOAB_EXAMPLES}
  examples/python/makefile
  examples/python/H5MToScrip.py
  examples/python/ScripToH5M.py
  examples/python/gr3rd.py
  examples/python/interrogate_mesh.py
  examples/python/laplaciansmoother.py
  examples/python/scrip3d.py )
SET(MOAB_EXAMPLES ${MOAB_EXAMPLES}
  examples/apps/makefile
  examples/apps/earth/makefile
  examples/apps/earth/AddFieldtoPG2.cpp
  examples/apps/earth/BoundaryContinents.cpp
  examples/apps/earth/ContinentsOnGlobe.cpp
  examples/apps/earth/addPCdata.cpp
  examples/apps/earth/copyPartition.cpp )

# The example makefiles include ../makefile.config, so the examples go in the
# same directory as makefile.config (as in the autotools install).
foreach (file ${MOAB_EXAMPLES})
  get_filename_component(_exdir ${file} DIRECTORY)
  string(REGEX REPLACE "^examples" "" _exdir "${_exdir}")
  install(FILES ${file} DESTINATION ${CMAKE_INSTALL_DATADIR}/examples${_exdir})
endforeach()

# lib/moab.config: the options this MOAB was configured with, one per line
# (autotools writes the configure arguments there).
set(_moab_config_lines "")
get_cmake_property(_moab_cache_vars CACHE_VARIABLES)
foreach (_v ${_moab_cache_vars})
  get_property(_t CACHE ${_v} PROPERTY TYPE)
  if (_t STREQUAL "INTERNAL" OR _t STREQUAL "STATIC" OR _t STREQUAL "UNINITIALIZED")
    continue()
  endif ()
  if (_v MATCHES "^(ENABLE_|MOAB_FORCE_|BUILD_SHARED_LIBS$|CMAKE_BUILD_TYPE$|CMAKE_INSTALL_PREFIX$|CMAKE_(C|CXX|Fortran)_COMPILER$|[A-Za-z0-9]+_(DIR|ROOT)$)"
      AND NOT "${${_v}}" STREQUAL "" AND NOT "${${_v}}" MATCHES "-NOTFOUND$")
    string(APPEND _moab_config_lines "-D${_v}=${${_v}}\n")
  endif ()
endforeach ()
file(WRITE "${PROJECT_BINARY_DIR}/moab.config" "${_moab_config_lines}")
if (NOT SKBUILD)
  install(FILES "${PROJECT_BINARY_DIR}/moab.config" DESTINATION ${CMAKE_INSTALL_LIBDIR})
endif ()

###################
# Doxygen Documentation
####################

# Find Doxygen
if(BUILD_DOCUMENTATION)

  find_package(Doxygen)
  if (DOXYGEN_FOUND)
    message(STATUS "Doxygen found: ${DOXYGEN_EXECUTABLE}")

    # Configure the Doxyfile
    set(DOXYGEN_IN ${CMAKE_CURRENT_SOURCE_DIR}/doc/user.dox.in)
    set(DOXYGEN_OUT ${CMAKE_CURRENT_BINARY_DIR}/Doxyfile)

    # Set variables for Doxyfile configuration
    set(top_srcdir ${CMAKE_CURRENT_SOURCE_DIR})
    set(top_builddir ${CMAKE_CURRENT_BINARY_DIR})
    set(PACKAGE_VERSION ${PACKAGE_VERSION})

    # Set Python patterns for pymoab
    if(ENABLE_PYMOAB)
      set(python_patterns "*.py *.pyx *.pxd")
    else()
      set(python_patterns "")
    endif()

    # Set filter program (empty for now, can be customized later)
    set(filter_program "")
    set(filter_sources "NO")

    # Set main page file
    set(USE_MDFILE_AS_MAINPAGE "doc/mainpage.md")

    # Configure the Doxyfile with CMake variables
    configure_file(${DOXYGEN_IN} ${DOXYGEN_OUT} @ONLY)

    # Add custom target for documentation
    add_custom_target(docs ALL
      COMMAND ${DOXYGEN_EXECUTABLE} ${DOXYGEN_OUT}
      WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
      COMMENT "Generating API documentation with Doxygen"
      VERBATIM
    )

    # Add dependency on MOAB library
    add_dependencies(docs MOAB)

    # Install documentation
    install(DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/html/
      DESTINATION ${MOABDocLocation}/api
      FILES_MATCHING PATTERN "*.html" PATTERN "*.css" PATTERN "*.js" PATTERN "*.png" PATTERN "*.gif"
    )

    # Add clean target for documentation
    add_custom_target(clean-docs
      COMMAND ${CMAKE_COMMAND} -E remove_directory ${CMAKE_CURRENT_BINARY_DIR}/html
      COMMAND ${CMAKE_COMMAND} -E remove_directory ${CMAKE_CURRENT_BINARY_DIR}/latex
      COMMAND ${CMAKE_COMMAND} -E remove_directory ${CMAKE_CURRENT_BINARY_DIR}/man
      COMMENT "Cleaning Doxygen documentation"
    )
  else()
    message(STATUS "Doxygen not found - documentation will not be generated")
  endif()

else()
  if(NOT BUILD_DOCUMENTATION)
    message(STATUS "Documentation has been disabled. Enable with -DBUILD_DOCUMENTATION=ON option.")
  endif(NOT BUILD_DOCUMENTATION)

endif()


feature_summary(WHAT ALL #ENABLED_FEATURES DISABLED_FEATURES PACKAGES_FOUND
                DESCRIPTION "MOAB Configuration Summary"
                INCLUDE_QUIET_PACKAGES
                FILENAME ${CMAKE_BINARY_DIR}/summary.log
                )
MESSAGE("-- MOAB Configuration summary has been written to ${CMAKE_BINARY_DIR}/summary.log.")

LOGGING_FINALIZE()
# All done.

# dump_cmake_variables("MPI_")
# dump_cmake_variables("HDF5")
