include_directories(
  ${CMAKE_CURRENT_SOURCE_DIR}
  ${CMAKE_SOURCE_DIR}/src
  ${CMAKE_BINARY_DIR}/src
  ${CMAKE_SOURCE_DIR}/tools/mbcoupler
  ${CMAKE_SOURCE_DIR}/src/moab/point_locater/lotte )

add_executable( mcnpmit main.cpp mcnpmit.cpp mcnpmit.hpp )
set_source_files_properties( main.cpp mcnpmit.cpp COMPILE_FLAGS "${MOAB_DEFINES}" )
target_link_libraries( mcnpmit mbcoupler MOAB )
if(PYMOAB_BINARY_RPATH)
  set_target_properties(mcnpmit PROPERTIES INSTALL_RPATH "${PYMOAB_BINARY_RPATH}")
endif()
install(
  TARGETS mcnpmit
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
  )
generate_and_install_python_script(mcnpmit)
