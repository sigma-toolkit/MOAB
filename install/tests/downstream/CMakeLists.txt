# Downstream CMake consumer of an installed MOAB, in three styles:
#   -DCONSUME=target     target_link_libraries(... MOAB::MOAB)   (recommended)
#   -DCONSUME=plain      target_link_libraries(... MOAB)
#   -DCONSUME=variables  MOAB_INCLUDE_DIRS / MOAB_DEFINITIONS / MOAB_LIBRARIES
# Configure with -DMOAB_DIR=<prefix>/lib/cmake/MOAB (or CMAKE_PREFIX_PATH).
cmake_minimum_required(VERSION 3.16)
project(moab_downstream CXX C)
set(CONSUME "target" CACHE STRING "target | plain | variables")

find_package(MOAB REQUIRED)
message(STATUS "MOAB ${MOAB_VERSION}: MOAB_INCLUDE_DIRS=${MOAB_INCLUDE_DIRS}")

# A parallel MOAB is compiled with MPI wrappers; use the same compilers
# (set CMAKE_CXX_COMPILER=${MOAB_CXX} when configuring, as the driver does).
add_executable(consumer consumer.cpp)
if(CONSUME STREQUAL "target")
  target_link_libraries(consumer PRIVATE MOAB::MOAB)
elseif(CONSUME STREQUAL "plain")
  target_link_libraries(consumer PRIVATE MOAB)
elseif(CONSUME STREQUAL "variables")
  target_include_directories(consumer PRIVATE ${MOAB_INCLUDE_DIRS})
  target_compile_definitions(consumer PRIVATE ${MOAB_DEFINITIONS})
  target_link_libraries(consumer PRIVATE ${MOAB_LIBRARIES})
else()
  message(FATAL_ERROR "unknown CONSUME=${CONSUME}")
endif()
# A static libMOAB pulls in Fortran-built BLAS/LAPACK; let the C++ linker
# drive the link (as MOAB's own tools do).
set_target_properties(consumer PROPERTIES LINKER_LANGUAGE CXX)
