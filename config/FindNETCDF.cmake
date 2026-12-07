#
# FindNETCDF.cmake
#
# This module finds the NETCDF library and headers for C.
#
# It sets the following variables:
#
#   NETCDF_FOUND       - True if NETCDF is found.
#   NETCDF_INCLUDES    - Path to the NETCDF C headers.
#   NETCDF_LIBRARIES   - Path to the NETCDF C library.
#   NETCDF_VERSION     - The found version of NETCDF.
#
set (NETCDF_DIR "/usr" CACHE PATH "Path to search for NETCDF header and library files" )
set (NETCDF_FOUND NO CACHE INTERNAL "Found NETCDF components successfully." )

# Query the nc-config script of the requested installation. Only the nc-config
# in ${NETCDF_DIR}/bin describes that installation: an nc-config found on PATH
# usually belongs to a different NetCDF (e.g. Debian/Ubuntu install the serial
# library's nc-config in /usr/bin, while the MPI build under
# /usr/lib/<arch>/netcdf/mpi ships none), so PATH is searched only when
# NETCDF_DIR is left at its default.
find_program(NC_CONFIG_EXECUTABLE NAMES nc-config PATHS ${NETCDF_DIR}/bin NO_DEFAULT_PATH)
if (NOT NC_CONFIG_EXECUTABLE AND "${NETCDF_DIR}" STREQUAL "/usr")
    find_program(NC_CONFIG_EXECUTABLE NAMES nc-config)
endif ()
if (NC_CONFIG_EXECUTABLE)
    execute_process(
        COMMAND ${NC_CONFIG_EXECUTABLE} --prefix
        OUTPUT_VARIABLE NETCDF_PREFIX
        OUTPUT_STRIP_TRAILING_WHITESPACE
    )
    # nc-config must describe the installation in NETCDF_DIR (compare real paths,
    # so symlinks and trailing slashes do not matter). If it does not, its flags
    # would point at another NetCDF: ignore it and search NETCDF_DIR directly.
    get_filename_component(_nc_dir_real "${NETCDF_DIR}" REALPATH)
    get_filename_component(_nc_prefix_real "${NETCDF_PREFIX}" REALPATH)
    if (NOT "${_nc_dir_real}" STREQUAL "${_nc_prefix_real}")
        message(WARNING "NETCDF_DIR (${NETCDF_DIR}) does not match the prefix reported by "
                        "${NC_CONFIG_EXECUTABLE} (${NETCDF_PREFIX}); ignoring nc-config and "
                        "searching NETCDF_DIR for the NetCDF headers and library")
        set(NC_CONFIG_EXECUTABLE "NC_CONFIG_EXECUTABLE-NOTFOUND" CACHE FILEPATH "nc-config of the NetCDF in NETCDF_DIR" FORCE)
    endif ()
endif ()
if (NC_CONFIG_EXECUTABLE)
    execute_process(
        COMMAND ${NC_CONFIG_EXECUTABLE} --includedir
        OUTPUT_VARIABLE NETCDF_INCLUDES
        OUTPUT_STRIP_TRAILING_WHITESPACE
    )
    # A shared libnetcdf carries its own dependencies: link it alone. Only a
    # static one needs everything `nc-config --libs --static` lists (which also
    # repeats the LDFLAGS NetCDF was built with).
    execute_process(
        COMMAND ${NC_CONFIG_EXECUTABLE} --libdir
        OUTPUT_VARIABLE _nc_libdir
        OUTPUT_STRIP_TRAILING_WHITESPACE
    )
    find_library(NETCDF_SHARED_LIBRARY NAMES netcdf
        PATHS "${_nc_libdir}" NO_DEFAULT_PATH)
    if (NETCDF_SHARED_LIBRARY AND NOT NETCDF_SHARED_LIBRARY MATCHES "\\${CMAKE_STATIC_LIBRARY_SUFFIX}$")
        set(NETCDF_LIBRARIES "${NETCDF_SHARED_LIBRARY}")
    else ()
        execute_process(
            COMMAND ${NC_CONFIG_EXECUTABLE} --libs --static
            OUTPUT_VARIABLE NETCDF_LIBRARIES_RAW
            OUTPUT_STRIP_TRAILING_WHITESPACE
        )
        include(ResolveCompilerPaths)
        # Resolve libraries from the raw string
        RESOLVE_LIBRARIES(NETCDF_LIBRARIES "${NETCDF_LIBRARIES_RAW}")
    endif ()

else(NC_CONFIG_EXECUTABLE)

    find_package(PkgConfig QUIET)
    pkg_check_modules(PC_NETCDF QUIET netcdf)

    # NETCDF_DIR first: the netcdf.pc found by pkg-config may describe another
    # NetCDF installation (e.g. the serial one next to an MPI build).
    find_path(NETCDF_INCLUDES
        NAMES netcdf.h
        HINTS ${NETCDF_DIR}/include ${PC_NETCDF_INCLUDE_DIRS}
    )

    find_library(NETCDF_LIBRARIES
        NAMES netcdf
        HINTS ${NETCDF_DIR}/lib ${NETCDF_DIR}/lib64 ${NETCDF_DIR} ${PC_NETCDF_LIBRARY_DIRS}
        NO_DEFAULT_PATH
    )

endif(NC_CONFIG_EXECUTABLE)

# Get the version of NETCDF if found
# (the NC_VERSION_* macros live in netcdf_meta.h, which netcdf.h does not include)
if (NETCDF_INCLUDES AND NETCDF_LIBRARIES AND EXISTS "${NETCDF_INCLUDES}/netcdf_meta.h")
    file(STRINGS "${NETCDF_INCLUDES}/netcdf_meta.h" _nc_version_lines
         REGEX "^#define[ \t]+NC_VERSION_(MAJOR|MINOR|PATCH)[ \t]+[0-9]+")
    foreach (_nc_part MAJOR MINOR PATCH)
        set(_nc_${_nc_part} "")
        foreach (_nc_line IN LISTS _nc_version_lines)
            if (_nc_line MATCHES "^#define[ \t]+NC_VERSION_${_nc_part}[ \t]+([0-9]+)")
                set(_nc_${_nc_part} "${CMAKE_MATCH_1}")
            endif ()
        endforeach ()
    endforeach ()
    if (NOT "${_nc_MAJOR}" STREQUAL "" AND NOT "${_nc_MINOR}" STREQUAL "" AND NOT "${_nc_PATCH}" STREQUAL "")
        set(NETCDF_VERSION "${_nc_MAJOR}.${_nc_MINOR}.${_nc_PATCH}")
    endif ()
endif ()

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(NETCDF
    REQUIRED_VARS NETCDF_INCLUDES NETCDF_LIBRARIES
    VERSION_VAR NETCDF_VERSION
)

# Check for parallel NetCDF support via nc-config or header presence
if (NETCDF_INCLUDES)
    # Prefer nc-config --has-parallel4 (checks if NetCDF was built with parallel HDF5)
    if (NC_CONFIG_EXECUTABLE)
        execute_process(
            COMMAND ${NC_CONFIG_EXECUTABLE} --has-parallel4
            OUTPUT_VARIABLE _nc_has_parallel4
            OUTPUT_STRIP_TRAILING_WHITESPACE
            ERROR_QUIET)
        if ("${_nc_has_parallel4}" STREQUAL "yes")
            set(NETCDF_PARALLEL TRUE)
        endif()
    else()
        # Fallback: check for netcdf_par.h header
        if (EXISTS "${NETCDF_INCLUDES}/netcdf_par.h")
            set(NETCDF_PARALLEL TRUE)
        endif()
    endif()
endif()

mark_as_advanced(NETCDF_INCLUDES NETCDF_LIBRARIES)
