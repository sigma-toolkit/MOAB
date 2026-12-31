####################################################################################
#       MOAB - CMake downstream application configuration/compilation template     #
#                                                                                  #
#  Configuration Usage:                                                            #
#       cmake -DMOAB_ROOT=${PATH_TO_MOAB_INSTALLATION} ${EXAMPLE_SRC_PATH}         #
####################################################################################
##                           DO NOT MODIFY BELOW                                  ##
####################################################################################
cmake_minimum_required ( VERSION 3.20 )

set ( MOAB_ROOT "" CACHE PATH "Path to MOAB library installation" )

# Use the compilers MOAB was built with (e.g. MPI wrappers). They must be set
# before project(), but find_package(MOAB) must come after it (MOABConfig.cmake
# defines imported targets), so read them from MOABConfig.cmake directly.
foreach ( _prefix ${MOAB_ROOT} ${MOAB_DIR} ${CMAKE_PREFIX_PATH} )
  foreach ( _cfg ${_prefix}/lib/cmake/MOAB/MOABConfig.cmake ${_prefix}/MOABConfig.cmake )
    if ( NOT _moab_config_file AND EXISTS ${_cfg} )
      set ( _moab_config_file ${_cfg} )
    endif ( )
  endforeach ( )
endforeach ( )
if ( _moab_config_file )
  file ( STRINGS ${_moab_config_file} _moab_compilers REGEX "^set\\(MOAB_(CC|CXX|FC) " )
  foreach ( _line ${_moab_compilers} )
    if ( _line MATCHES "^set\\(MOAB_(CC|CXX|FC) \"([^\" ]+)" )
      set ( _lang_CC C )
      set ( _lang_CXX CXX )
      set ( _lang_FC Fortran )
      set ( _lang ${_lang_${CMAKE_MATCH_1}} )
      if ( NOT CMAKE_${_lang}_COMPILER )
        set ( CMAKE_${_lang}_COMPILER ${CMAKE_MATCH_2} )
      endif ( )
    endif ( )
  endforeach ( )
endif ( )

####################################################################################
##                      MODIFY BELOW AS NECESSARY                                 ##
##     (Replace `ExampleMOABProgram` with your source file name)                  ##
####################################################################################

project ( MOAB_CMAKE_TEMPLATE_EXAMPLE LANGUAGES C CXX )

find_package ( MOAB REQUIRED HINTS ${MOAB_ROOT} ${MOAB_ROOT}/lib/cmake/MOAB )
message ( STATUS "Found MOAB ${MOAB_VERSION} at: ${MOAB_DIR}" )

add_executable ( ExampleMOABProgram ExampleMOABProgram.cpp )
target_compile_definitions ( ExampleMOABProgram PRIVATE "MESH_DIR=\"${MOAB_MESH_DIR}\"" )
target_include_directories ( ExampleMOABProgram PRIVATE ${MOAB_INCLUDE_DIRS} )
target_link_libraries ( ExampleMOABProgram PRIVATE ${MOAB_LIBRARIES} )
