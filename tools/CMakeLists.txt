# Documentation
# Optional tools
set( MOAB_BUILD_MBCONVERT    TRUE  CACHE INTERNAL  "Build the MOAB mesh converter tool?"           )
set( MOAB_BUILD_HEXMODOPS    TRUE  CACHE INTERNAL  "Build the hexahedral modops tool?"             )
set( MOAB_BUILD_MBSIZE       TRUE  CACHE INTERNAL  "Build the mbsize tool?"                        )
set( MOAB_BUILD_MBMERGE      TRUE  CACHE INTERNAL  "Build the mbmerge tool?"                       )
set( MOAB_BUILD_MBMEM        TRUE  CACHE INTERNAL  "Build the mbmem tool?"                         )
set( MOAB_BUILD_MBSKIN       TRUE  CACHE INTERNAL  "Build the mbskin tool?"                        )
set( MOAB_BUILD_MBDEPTH      TRUE  CACHE INTERNAL  "Build the mbdepth tool?"                       )
set( MOAB_BUILD_MBTAGPROP    TRUE  CACHE INTERNAL  "Build the mbtagprop tool?"                     )
set( MOAB_BUILD_MBGSETS      TRUE  CACHE INTERNAL  "Build the mbgsets tool?"                       )
set( MOAB_BUILD_SPHEREDECOMP TRUE  CACHE INTERNAL  "Build the sphere decomposition tool?"          )
set( MOAB_BUILD_MBSURFPLOT   TRUE  CACHE INTERNAL  "Build the mbsurfplot application?"             )
set( MOAB_BUILD_MBPART       FALSE CACHE INTERNAL  "Build the mbpart (Zoltan-based) partitioner?"  )
set( MOAB_BUILD_MBSLAVEPART  TRUE  CACHE INTERNAL  "Build the slave partitioner tool?"             )
set( MOAB_BUILD_MBCOUPLER    TRUE  CACHE INTERNAL  "Build the mesh coupler tool?"                  )
set( MOAB_BUILD_MBHONODES    TRUE  CACHE INTERNAL  "Build the hex8 to hex27 converter tool?"       )
set( MOAB_BUILD_MBUMR        TRUE  CACHE INTERNAL  "Build the uniform mesh refinement tool?"       )
set( MOAB_BUILD_MBQUALITY    TRUE  CACHE INTERNAL  "Build the quality metrics tool?"               )
set( MOAB_BUILD_MBTEMPEST    FALSE CACHE INTERNAL  "Build the TempestRemap coupler tool?"          )
set( MOAB_BUILD_MBCMPMAPS    FALSE CACHE INTERNAL  "Build the remapping weights comparison tool?"  )
set( MOAB_BUILD_MBCMPFILES   FALSE CACHE INTERNAL  "Build the h5m mesh/data comparison tool?"      )
set( MOAB_BUILD_MBVISUMAP    FALSE CACHE INTERNAL  "Build the remapping weight visualization tool?")
set( MOAB_BUILD_MBCLEANTAGS  FALSE CACHE INTERNAL  "Build the tag modification and cleaning tool?" )
set( MOAB_BUILD_MBINTXCHK    FALSE CACHE INTERNAL  "Build the intersection-area verifier (mbintxchk)?" )
set( MOAB_BUILD_H5MTOSCRIP   FALSE CACHE INTERNAL  "Build the h5m->SCRIP map converter (h5mtoscrip)?" )
set( MOAB_BUILD_MBADDNC      FALSE CACHE INTERNAL  "Build the NetCDF data adder tool (mbaddnc)?" )
set( MOAB_BUILD_MBADDCHUNK   FALSE CACHE INTERNAL  "Build the NetCDF chunked-data adder tool (mbaddchunk)?" )
set( MOAB_BUILD_MBEDGESPLIT  FALSE CACHE INTERNAL  "Build the edge-split tool (mbedgesplit)?" )

include_directories(
  ${CMAKE_BINARY_DIR}
  ${CMAKE_BINARY_DIR}/src
  ${CMAKE_BINARY_DIR}/src/parallel
  ${CMAKE_SOURCE_DIR}/src
  ${CMAKE_SOURCE_DIR}/src/parallel
  ${CMAKE_CURRENT_SOURCE_DIR}
)

if (MOAB_HAVE_TEMPESTREMAP)
  include_directories( ${TEMPESTREMAP_INCLUDES} ${EIGEN3_INCLUDE_DIR} )
  set(MOAB_BUILD_MBTEMPEST ${MOAB_HAVE_TEMPESTREMAP})
  # Enable mbcmpmaps when TempestRemap is available (implies Eigen3); it also needs NetCDF,
  # which a PnetCDF-only TempestRemap build does not have (as in tools/Makefile.am)
  if (MOAB_HAVE_NETCDF)
    set(MOAB_BUILD_MBCMPMAPS TRUE)
  endif (MOAB_HAVE_NETCDF)
endif (MOAB_HAVE_TEMPESTREMAP)

# Build mbpart if Zoltan or Metis is configured
if (MOAB_HAVE_ZOLTAN OR MOAB_HAVE_METIS)
  set(MOAB_BUILD_MBPART TRUE)
endif(MOAB_HAVE_ZOLTAN OR MOAB_HAVE_METIS)

set(MOAB_BUILD_MBCMPFILES ${MOAB_HAVE_HDF5})

# Match autotools' default-on behavior for these HDF5-dependent tools so the
# CMake build installs the same binary set when prerequisites are present
# (see tools/Makefile.am: bin_PROGRAMS under `if HAVE_HDF5` / `if HAVE_NETCDF`).
if (MOAB_HAVE_HDF5)
  set(MOAB_BUILD_MBINTXCHK TRUE)
  set(MOAB_BUILD_MBCLEANTAGS TRUE)
  if (MOAB_HAVE_NETCDF)
    set(MOAB_BUILD_MBADDNC     TRUE)
    set(MOAB_BUILD_MBADDCHUNK  TRUE)
    set(MOAB_BUILD_MBEDGESPLIT TRUE)
    if (MOAB_HAVE_EIGEN3)
      set(MOAB_BUILD_MBVISUMAP TRUE)
    endif (MOAB_HAVE_EIGEN3)
  endif (MOAB_HAVE_NETCDF)
endif (MOAB_HAVE_HDF5)

# h5mtoscrip is bundled with mbtempest in autotools (`ENABLE_mbtempest` adds
# both binaries); mirror that here.
if (MOAB_HAVE_TEMPESTREMAP)
  set(MOAB_BUILD_H5MTOSCRIP TRUE)
endif (MOAB_HAVE_TEMPESTREMAP)

set( TOOLS_LINK_LIBS MOAB ${LAPACK_LIBRARIES} ${BLAS_LIBRARIES} )

macro(add_moab_tool target source_file variable)
  add_executable(${target} ${source_file})
  set_source_files_properties(${source_file} COMPILE_FLAGS "${MOAB_DEFINES}")
  target_link_libraries(${target} ${TOOLS_LINK_LIBS} ${ARGN})
  # MOABConfig.h is configured in the top-level directory: export the flag there
  set( ${variable} 1 )
  set( ${variable} 1 PARENT_SCOPE )
  if(PYMOAB_BINARY_RPATH)
    # Set the install RPATH
    set_target_properties(${target} PROPERTIES INSTALL_RPATH "${PYMOAB_BINARY_RPATH}")
  endif()
  install(
    TARGETS ${target}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
  )
  generate_and_install_python_script(${target})
endmacro()

# MBSIZE
if ( MOAB_BUILD_MBSIZE )
  add_moab_tool( mbsize "size.cpp;measure.cpp" MOAB_HAVE_MBSIZE )
  SET(MOAB_DOCS ${MOAB_DOCS} docs/mbsize.md docs/measure.md)
endif ( )

# MBMERGE
if ( MOAB_BUILD_MBMERGE )
  add_moab_tool( mbmerge merge.cpp MOAB_HAVE_MBMERGE )
  SET(MOAB_DOCS ${MOAB_DOCS} docs/mbmerge.md)
endif ( )


# MBMEM
if ( MOAB_BUILD_MBMEM )
  add_moab_tool( mbmem mbmem.cpp MOAB_HAVE_MBMEM )
  SET(MOAB_DOCS ${MOAB_DOCS} docs/mbmem.md)
endif ( )

# MBCONVERT
if ( MOAB_BUILD_MBCONVERT )
  add_moab_tool( mbconvert convert.cpp MOAB_HAVE_MBCONVERT "${TEMPESTREMAP_LIBRARIES}" )
  SET(MOAB_DOCS ${MOAB_DOCS} docs/mbconvert.md)
endif ( )

# MBHONODES
if ( MOAB_BUILD_MBHONODES )
  add_moab_tool( mbhonodes honodes.cpp MOAB_HAVE_MBHONODES )
  SET(MOAB_DOCS ${MOAB_DOCS} docs/mbhonodes.md)
endif ( )

# MBDEPTH
if ( MOAB_BUILD_MBDEPTH )
  add_moab_tool( mbdepth depth.cpp MOAB_HAVE_MBDEPTH )
  SET(MOAB_DOCS ${MOAB_DOCS} docs/mbdepth.md)
endif ( )

# MBSKIN
if ( MOAB_BUILD_MBSKIN )
  add_moab_tool( mbskin skin.cpp MOAB_HAVE_MBSKIN )
  SET(MOAB_DOCS ${MOAB_DOCS} docs/mbskin.md)
endif ( )

# MBSURFPLOT
if ( MOAB_BUILD_MBSURFPLOT )
  add_moab_tool( mbsurfplot surfplot.cpp MOAB_HAVE_MBSURFPLOT )
  SET(MOAB_DOCS ${MOAB_DOCS} docs/mbsurfplot.md)
endif ( )

# MBTAGPROP
if ( MOAB_BUILD_MBTAGPROP )
  add_moab_tool( mbtagprop "parse.cpp;propagate_tags.cpp" MOAB_HAVE_MBTAGPROP )
  SET(MOAB_DOCS ${MOAB_DOCS} docs/mbtagprop.md)
endif ( )

# MBGSETS
if ( MOAB_BUILD_MBGSETS )
  add_moab_tool( mbgsets gsets.cpp MOAB_HAVE_MBGSETS )
  SET(MOAB_DOCS ${MOAB_DOCS} docs/mbgsets.md)
endif( )

# MBUMR
if ( MOAB_BUILD_MBUMR )
  add_moab_tool( mbumr umr.cpp MOAB_HAVE_MBUMR )
  SET(MOAB_DOCS ${MOAB_DOCS} docs/mbumr.md)
endif( )

# MBSLAVEPART
if ( MOAB_BUILD_MBSLAVEPART )
  add_moab_tool( mbslavepart mbslavepart.cpp MOAB_HAVE_MBSLAVEPART )
  SET(MOAB_DOCS ${MOAB_DOCS} docs/mbslavepart.md)
endif( )

# MBTEMPEST
if ( MOAB_BUILD_MBTEMPEST )
  add_moab_tool( mbtempest mbtempest.cpp MOAB_HAVE_MBTEMPEST "${TEMPESTREMAP_LIBRARIES}")
  SET(MOAB_DOCS ${MOAB_DOCS} docs/mbtempest.md)
endif( )

# H5MTOSCRIP — bundles with mbtempest in autotools; same here.
if ( MOAB_BUILD_H5MTOSCRIP )
  add_moab_tool( h5mtoscrip h5mtoscrip.cpp MOAB_HAVE_H5MTOSCRIP "${TEMPESTREMAP_LIBRARIES}")
  SET(MOAB_DOCS ${MOAB_DOCS} docs/h5mtoscrip.md)
endif( )

# MBINTXCHK — verifies a precomputed intersection's per-cell areas.
if ( MOAB_BUILD_MBINTXCHK )
  add_moab_tool( mbintxchk mbIntxCheck.cpp MOAB_HAVE_MBINTXCHK )
  SET(MOAB_DOCS ${MOAB_DOCS} docs/mbIntxCheck.md)
endif( )

# MBADDNC / MBADDCHUNK / MBEDGESPLIT — NetCDF data manipulation utilities.
if ( MOAB_BUILD_MBADDNC )
  add_moab_tool( mbaddnc addncdata.cpp MOAB_HAVE_MBADDNC )
  SET(MOAB_DOCS ${MOAB_DOCS} docs/mbaddnc.md)
endif( )
if ( MOAB_BUILD_MBADDCHUNK )
  add_moab_tool( mbaddchunk mbaddchunk.cpp MOAB_HAVE_MBADDCHUNK )
  SET(MOAB_DOCS ${MOAB_DOCS} docs/mbaddchunk.md)
endif( )
if ( MOAB_BUILD_MBEDGESPLIT )
  add_moab_tool( mbedgesplit mbedgesplit.cpp MOAB_HAVE_MBEDGESPLIT )
  SET(MOAB_DOCS ${MOAB_DOCS} docs/mbedgesplit.md)
endif( )

if (MOAB_HAVE_NETCDF OR MOAB_HAVE_PNETCDF)

  # MOAB_BUILD_MBCMPMAPS
  if ( MOAB_BUILD_MBCMPMAPS )
    add_moab_tool( mbcmpmaps compareMaps.cpp MOAB_HAVE_MBCMPMAPS )
    SET(MOAB_DOCS ${MOAB_DOCS} docs/compareMaps.md)
  endif( )

  # MBVISUMAP
  if ( MOAB_BUILD_MBVISUMAP )
    # Source file is visuMap.cpp (the legacy "Vtk" suffix in this
    # reference pointed at a file that doesn't exist; aligned with
    # tools/Makefile.am which uses visuMap.cpp).
    add_moab_tool( mbvisumap visuMap.cpp MOAB_HAVE_MBVISUMAP )
    SET(MOAB_DOCS ${MOAB_DOCS} docs/mbvisumap.md)
  endif( )

endif (MOAB_HAVE_NETCDF OR MOAB_HAVE_PNETCDF)

# MBCMPFILES
if ( MOAB_BUILD_MBCMPFILES )
  add_moab_tool( mbcmpfiles compareFiles.cpp MOAB_HAVE_MBCMPFILES )
  SET(MOAB_DOCS ${MOAB_DOCS} docs/compareFiles.md)
endif( )

# MBQUALITY
if ( MOAB_BUILD_MBQUALITY )
  add_moab_tool( mbquality quality.cpp MOAB_HAVE_MBQUALITY )
  SET(MOAB_DOCS ${MOAB_DOCS} docs/mbquality.md)
endif( )

# MOAB_BUILD_MBCLEANTAGS
if ( MOAB_BUILD_MBCLEANTAGS )
  add_moab_tool( mbcleantags cleanTags.cpp MOAB_HAVE_MBCLEANTAGS )
  SET(MOAB_DOCS ${MOAB_DOCS} docs/mbcleantags.md)
endif( )


# MBPART
if ( MOAB_BUILD_MBPART )
  set(MOAB_BUILD_MBPART ON)
  # Build the mbpart executable
  add_moab_tool( mbpart mbpart.cpp MOAB_HAVE_MBPART "${ZOLTAN_LIBRARIES}" "${PARMETIS_LIBRARIES}" "${METIS_LIBRARIES}" )
  SET(MOAB_DOCS ${MOAB_DOCS} docs/mbpart.md)
  include_directories( ${ZOLTAN_INCLUDES} ${PARMETIS_INCLUDES} ${METIS_INCLUDES} )
endif ( MOAB_BUILD_MBPART )

# MBCoupler, and mcnpmit which uses it (both need MPI, as in autotools)
if ( MOAB_HAVE_MPI AND MPI_FOUND AND MOAB_BUILD_MBCOUPLER )
  add_subdirectory( mbcoupler )
  set( MOAB_HAVE_MBCOUPLER 1 PARENT_SCOPE )
  add_subdirectory( mcnpmit )
  set( MOAB_HAVE_MCNPMIT 1 PARENT_SCOPE )
  SET(MOAB_DOCS ${MOAB_DOCS} docs/mcnpmit.md)
endif ( )

# parread: parallel read benchmark, built but not installed
if ( MOAB_HAVE_MPI AND MPI_FOUND )
  add_executable( parread parread.cpp )
  set_source_files_properties( parread.cpp COMPILE_FLAGS "${MOAB_DEFINES}" )
  target_link_libraries( parread ${TOOLS_LINK_LIBS} )
endif ( )

# cgm2moab, quads_to_tris
add_subdirectory( geometry )

# hexmodops
if( MOAB_BUILD_HEXMODOPS )
  add_moab_tool( hexmodops makeops.cpp MOAB_HAVE_HEXMODOPS )
  SET(MOAB_DOCS ${MOAB_DOCS} docs/hexmodops.md)
endif()

# MBSPHEREDECOMP
if ( MOAB_BUILD_SPHEREDECOMP )
  add_moab_tool( spheredecomp "SphereDecomp.cpp;SphereDecomp.hpp;sphere_decomp.cpp" MOAB_HAVE_SPHEREDECOMP )
  SET(MOAB_DOCS ${MOAB_DOCS} docs/spheredecomp.md)
endif ( )

# Always install the tools doc index + tools-overview, regardless of which
# individual tools were enabled.
SET(MOAB_DOCS ${MOAB_DOCS} docs/README.md docs/tools.md)

install(FILES ${MOAB_DOCS} DESTINATION ${MOABDocLocation})
