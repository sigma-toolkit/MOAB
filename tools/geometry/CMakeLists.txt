include_directories(
  ${CMAKE_CURRENT_BINARY_DIR}
  ${CMAKE_CURRENT_SOURCE_DIR}
  ${CMAKE_BINARY_DIR}
  ${CMAKE_SOURCE_DIR}/src
  ${CMAKE_BINARY_DIR}/src
  ${CMAKE_SOURCE_DIR}/tools )

if ( CGM_FOUND )
  include_directories( ${CGM_INCLUDE_DIRS} )
endif( )

if ( MOAB_HAVE_CGM AND MOAB_ENABLE_TESTING )
  target_link_libraries( test_geom ${CGM_LIBRARIES} )
endif()

# cgm2moab reads a faceted geometry from any MOAB-readable file and only uses
# the MOAB API, so it is built with or without CGM (as in autotools).
add_executable( cgm2moab cgm2moab.cpp obb_analysis.cpp cgm2moab.hpp )
target_link_libraries( cgm2moab MOAB )
if(PYMOAB_BINARY_RPATH)
  set_target_properties(cgm2moab PROPERTIES INSTALL_RPATH "${PYMOAB_BINARY_RPATH}")
endif()
install(
  TARGETS cgm2moab
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
  )
generate_and_install_python_script(cgm2moab)

# Not installed
add_executable( quads_to_tris quads_to_tris_driver.cpp quads_to_tris.cpp quads_to_tris.hpp )
target_link_libraries( quads_to_tris MOAB )
