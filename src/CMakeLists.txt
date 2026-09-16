SET(CMAKE_WINDOWS_EXPORT_ALL_SYMBOLS ON)

include_directories(${CMAKE_CURRENT_SOURCE_DIR}
                    ${CMAKE_CURRENT_BINARY_DIR}
                    parallel
                    io io/mhdf
                    earthsystem/io
                    ${MOAB_BINARY_DIR}/src/parallel )

if(MOAB_HAVE_MPI AND MPI_FOUND)
  add_subdirectory(parallel)
  set( MOAB_MPI moabpar )
  set( MOABPAR_OBJECTS $<TARGET_OBJECTS:moabpar> )
endif()

#Create the moab/EntityHandle.hpp file
file(READ ${CMAKE_CURRENT_SOURCE_DIR}/moab/EntityHandle.hpp.in infile2)
string( REGEX REPLACE "#undef" "#cmakedefine" outstring2 "${infile2}" )
file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/moab/EntityHandle.hpp.in" "${outstring2}")
configure_file(${CMAKE_CURRENT_BINARY_DIR}/moab/EntityHandle.hpp.in ${CMAKE_CURRENT_BINARY_DIR}/moab/EntityHandle.hpp)

set(moab_link_lib)
add_subdirectory(io)
add_subdirectory(earthsystem)

if( MOAB_HAVE_HDF5 )
  include_directories(${HDF5_INCLUDES})
  set( MOAB_HDF_LIBS ${HDF5_LIBRARIES} )
endif()
if( MOAB_HAVE_NETCDF )
  include_directories(${NETCDF_INCLUDES})
  if ( MOAB_HAVE_MPI )
    set( MOAB_NETCDF_LIBS ${PNETCDF_LIBRARIES} ${NETCDF_LIBRARIES} )
  else ( MOAB_HAVE_MPI )
    set( MOAB_NETCDF_LIBS ${NETCDF_LIBRARIES} )
  endif ( MOAB_HAVE_MPI )
elseif( MOAB_HAVE_PNETCDF )
  # PnetCDF without NetCDF-C
  include_directories(${PNETCDF_INCLUDES})
  set( MOAB_NETCDF_LIBS ${PNETCDF_LIBRARIES} )
endif()


set(MOAB_LIB_SOURCES
        AdaptiveKDTree.cpp
        AEntityFactory.hpp AEntityFactory.cpp
        AffineXform.hpp    AffineXform.cpp
        AxisBox.hpp        AxisBox.cpp
        BitPage.hpp        BitPage.cpp
        BitTag.hpp         BitTag.cpp
        BoundBox.cpp
        BSPTree.cpp
        BSPTreePoly.cpp
        BVHTree.cpp
        CN.cpp
        CartVect.cpp
        Core.cpp
        DebugOutput.hpp DebugOutput.cpp
        DenseTag.hpp    DenseTag.cpp
        DualTool.cpp
        ElementSequence.hpp
        EntitySequence.hpp  EntitySequence.cpp
        ErrorHandler.cpp
        ErrorOutput.hpp  ErrorOutput.cpp
        Factory.cpp
        FBEngine.cpp
        FileOptions.cpp
        GeomUtil.cpp
        GeomTopoTool.cpp
        GeomQueryTool.cpp
        HalfFacetRep.cpp
        HigherOrderFactory.cpp
        HomXform.cpp
        iMOAB.cpp
        Internals.hpp
        LloydSmoother.cpp
        MBCNArrays.hpp
        MergeMesh.cpp
        MeshSet.hpp         MeshSet.cpp
        MeshSetSequence.hpp MeshSetSequence.cpp
        MeshTag.hpp         MeshTag.cpp
        MeshTopoUtil.cpp
        OrientedBox.cpp
        OrientedBoxTreeTool.cpp
        lotte/poly.c
        lotte/findpt.c
        lotte/errmem.c
        lotte/tensor.c
        local_discretization/ElemEvaluator.cpp
        local_discretization/LinearHex.cpp
        local_discretization/LinearQuad.cpp
        local_discretization/LinearTet.cpp
        local_discretization/LinearTri.cpp
        local_discretization/QuadraticHex.cpp
        MeshGeneration.cpp
        NestedRefine.cpp
        PolyElementSeq.hpp  PolyElementSeq.cpp
        ProgOptions.cpp
        Range.cpp
        RangeSeqIntersectIter.hpp RangeSeqIntersectIter.cpp
        ReadUtil.hpp              ReadUtil.cpp
        ReaderWriterSet.cpp
        ReorderTool.cpp
        ScdElementData.hpp        ScdElementData.cpp
        ScdInterface.cpp
        ScdVertexData.hpp         ScdVertexData.cpp
        SequenceData.hpp          SequenceData.cpp
        SequenceManager.hpp       SequenceManager.cpp
        SetIterator.cpp
        Skinner.cpp
        SmoothCurve.hpp           SmoothCurve.cpp
        SmoothFace.hpp            SmoothFace.cpp
        SparseTag.hpp             SparseTag.cpp
        SpatialLocator.cpp
        SpectralMeshTool.cpp
        StructuredElementSeq.hpp  StructuredElementSeq.cpp
        SweptElementData.hpp      SweptElementData.cpp
        SweptElementSeq.hpp       SweptElementSeq.cpp
        SweptVertexData.hpp       SweptVertexData.cpp
        SysUtil.hpp               SysUtil.cpp
        TagCompare.hpp
        TagInfo.hpp               TagInfo.cpp
        TupleList.cpp
        Tree.cpp
        Types.cpp
        TypeSequenceManager.hpp   TypeSequenceManager.cpp
        UnstructuredElemSeq.hpp   UnstructuredElemSeq.cpp
        Util.cpp
        VarLenDenseTag.hpp        VarLenDenseTag.cpp
        VarLenSparseTag.hpp       VarLenSparseTag.cpp
        VarLenTag.hpp
        VertexSequence.hpp        VertexSequence.cpp
        WriteUtil.hpp             WriteUtil.cpp
        verdict/v_vector.h
        verdict/V_EdgeMetric.cpp
        verdict/V_GaussIntegration.cpp
        verdict/V_HexMetric.cpp
        verdict/V_KnifeMetric.cpp
        verdict/V_PyramidMetric.cpp
        verdict/V_QuadMetric.cpp
        verdict/V_TetMetric.cpp
        verdict/V_TriMetric.cpp
        verdict/V_WedgeMetric.cpp
        verdict/VerdictVector.cpp
        verdict/VerdictWrapper.cpp
        verdict/verdict_defines.hpp
        verdict/VerdictVector.hpp
        verdict/V_GaussIntegration.hpp
        moab_mpe.h )

set( MOAB_INSTALL_HEADERS
        moab/AdaptiveKDTree.hpp
        moab/BoundBox.hpp
        moab/BSPTree.hpp
        moab/BSPTreePoly.hpp
        moab/BVHTree.hpp
        moab/CN.hpp
        moab/CartVect.hpp
        moab/Compiler.hpp
        moab/Core.hpp
        moab/CpuTimer.hpp
        moab/DualTool.hpp
        moab/Error.hpp
        moab/GeomTopoTool.hpp
        moab/GeomQueryTool.hpp
        moab/HalfFacetRep.hpp
        moab/HigherOrderFactory.hpp
        moab/HomXform.hpp
        moab/EntityType.hpp
        moab/ErrorHandler.hpp
        moab/FBEngine.hpp
        moab/FileOptions.hpp
        moab/FindPtFuncs.h
        moab/Forward.hpp
        moab/GeomUtil.hpp
        moab/iMOAB.h
        moab/Interface.hpp
        moab/earthsystem/intx_mesh/Intx2Mesh.hpp
        moab/earthsystem/intx_mesh/IntxUtils.hpp
        moab/earthsystem/intx_mesh/Intx2MeshInPlane.hpp
        moab/earthsystem/intx_mesh/Intx2MeshOnSphere.hpp
        moab/earthsystem/intx_mesh/Intx2MeshEdges.hpp
        moab/earthsystem/intx_mesh/IntxRllCssphere.hpp
        moab/LloydSmoother.hpp
        moab/point_locater/tree/common_tree.hpp
        moab/point_locater/tree/element_tree.hpp
        moab/point_locater/tree/bvh_tree.hpp
        moab/point_locater/io.hpp
        moab/point_locater/element_maps/linear_hex_map.hpp
        moab/point_locater/element_maps/linear_tet_map.hpp
        moab/point_locater/element_maps/spectral_hex_map.hpp
        moab/point_locater/element_maps/quadratic_hex_map.hpp
        moab/point_locater/point_locater.hpp
        moab/point_locater/parametrizer.hpp
        moab/discrete_geometry/DGMSolver.hpp
        moab/discrete_geometry/HiReconstruction.hpp
        moab/ElemEvaluator.hpp
        moab/local_discretization/LinearHex.hpp
        moab/local_discretization/LinearQuad.hpp
        moab/local_discretization/LinearTet.hpp
        moab/local_discretization/LinearTri.hpp
        moab/local_discretization/QuadraticHex.hpp
        moab/Matrix3.hpp
        moab/MergeMesh.hpp
        moab/MeshTopoUtil.hpp
        moab/MeshGeneration.hpp
        moab/OrientedBox.hpp
        moab/OrientedBoxTreeTool.hpp
        moab/PartitionerBase.hpp
        moab/ProgOptions.hpp
        moab/Range.hpp
        moab/RangeMap.hpp
        moab/ReadUtilIface.hpp
        moab/ReaderIface.hpp
        moab/ReaderWriterSet.hpp
        moab/ReorderTool.hpp
        moab/NestedRefine.hpp
        moab/NestedRefineTemplates.hpp
        moab/ScdInterface.hpp
        moab/SetIterator.hpp
        moab/Skinner.hpp
        moab/SpatialLocator.hpp
        moab/SpatialLocatorTimes.hpp
        moab/SpectralMeshTool.hpp
        moab/Tree.hpp
        moab/TreeStats.hpp
        moab/TupleList.hpp
        moab/Types.hpp
        moab/mhdf_public.h
        moab/UnknownInterface.hpp
        moab/Util.hpp
        moab/WriteUtilIface.hpp
        moab/WriterIface.hpp
        moab/verdict.h
        moab/verdict/VerdictWrapper.hpp
        moab/win32_config.h
        MBEntityType.h
        MBCN.h
        MBCN_protos.h
        MBTagConventions.hpp )


if ( ENABLE_FORTRAN )
  set(MOAB_LIB_SOURCES ${MOAB_LIB_SOURCES} iMOABF.F90 )
  set_source_files_properties(iMOABF.F90  PROPERTIES COMPILE_FLAGS "${CMAKE_Fortran_FLAGS}")
  install(FILES ${CMAKE_CURRENT_BINARY_DIR}/imoab.mod DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/)
endif ( ENABLE_FORTRAN )

set( MOAB_GENERATED_INSTALL_HEADERS
     ${CMAKE_CURRENT_BINARY_DIR}/moab/EntityHandle.hpp
     ${CMAKE_CURRENT_BINARY_DIR}/moab/MOABConfig.h
     ${CMAKE_CURRENT_BINARY_DIR}/moab_export.h
  )

if (MOAB_HAVE_ZOLTAN)
  set( MOAB_LIB_SOURCES ${MOAB_LIB_SOURCES}
          ZoltanPartitioner.cpp )
  set( MOAB_INSTALL_HEADERS ${MOAB_INSTALL_HEADERS}
          moab/ZoltanPartitioner.hpp )
  include_directories( ${ZOLTAN_INCLUDES} )
endif()

if (MOAB_HAVE_METIS)
  set( MOAB_LIB_SOURCES ${MOAB_LIB_SOURCES}
        MetisPartitioner.cpp )
  set( MOAB_INSTALL_HEADERS ${MOAB_INSTALL_HEADERS}
        moab/MetisPartitioner.hpp )

endif()

if (MOAB_HAVE_MPI AND MPI_FOUND)
  # ParCommGraph builds in src/earthsystem/parallel; only the public header is
  # declared here so it is installed with the rest.
  set( MOAB_INSTALL_HEADERS ${MOAB_INSTALL_HEADERS}
        moab/earthsystem/parallel/ParCommGraph.hpp )
endif()

if (MOAB_HAVE_TEMPESTREMAP)
  # Remapping sources build in src/earthsystem/remapping; only the public
  # headers are declared here so they are installed with the rest.
  set( MOAB_INSTALL_HEADERS ${MOAB_INSTALL_HEADERS}
        moab/earthsystem/remapping/Remapper.hpp
        moab/earthsystem/remapping/TempestRemapper.hpp
        moab/earthsystem/remapping/TempestOnlineMap.hpp
        moab/earthsystem/remapping/IntegerReprosum.hpp
        moab/earthsystem/remapping/SharedDofDirectory.hpp
        moab/earthsystem/remapping/GllRowAssembler.hpp )

endif (MOAB_HAVE_TEMPESTREMAP)

add_library(
  MOAB
  ${MOAB_LIB_SOURCES} ${MOAB_INSTALL_HEADERS} ${MOAB_GENERATED_INSTALL_HEADERS}
  $<TARGET_OBJECTS:moabio>
  ${MOAB_EARTHSYSTEM_OBJECTS}
  ${MOABPAR_OBJECTS}
  ${MDHF_OBJ}
  )

include(CMakeLibraryFuncs)
SciFixupLibrary(MOAB MOAB MOAB)

# MOAB::MOAB is the name find_package() gives consumers, so offer it here too.
# A project that pulls MOAB in with add_subdirectory() then links the same name
# as one that finds an installed MOAB.
add_library(MOAB::MOAB ALIAS MOAB)

# Public headers are reached as <moab/Core.hpp> and <MBEntityType.h>, so the
# include roots are this directory and its binary counterpart, which is where
# MOABConfig.h and the generate_export_header() output land.  Only the
# INSTALL_INTERFACE was set before, which left the exported build-tree target
# with no usable include path at all.
target_include_directories(MOAB
  PUBLIC
  "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>"
  "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}>"
  "$<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>")

generate_export_header(MOAB)

if(PYMOAB_LIBRARY_RPATH)
  set_target_properties(
    MOAB
    PROPERTIES
    COMPILE_FLAGS "-DIS_BUILDING_MB ${MOAB_DEFINES}"
    CMAKE_SHARED_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS}"
    INSTALL_RPATH "${PYMOAB_LIBRARY_RPATH}"
    )
else()
  set_target_properties(
    MOAB
    PROPERTIES
    COMPILE_FLAGS "-DIS_BUILDING_MB ${MOAB_DEFINES}"
    CMAKE_SHARED_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS}"
    VERSION ${MOAB_VERSION}
    SOVERSION ${MOAB_VERSION_MAJOR}
    )
endif()

set(MOAB_ALL_LIBS ${MOAB_LIBRARIES} ${TEMPESTREMAP_LIBRARIES} ${NETCDF_LIBRARIES} ${PNETCDF_LIBRARIES} ${HDF5_LIBRARIES} ${ZOLTAN_LIBRARIES} ${PARMETIS_LIBRARIES} ${METIS_LIBRARIES} ${MPI_LIBRARIES} ${LAPACK_LIBRARIES} ${BLAS_LIBRARIES} )

# When Fortran-driven executables link against libMOAB (a C++ static library),
# the Fortran linker may not automatically include the C++ standard library.
# This is common with NVHPC/PGI and Intel Fortran compilers, and with Cray
# compiler wrappers where CMAKE_CXX_IMPLICIT_LINK_LIBRARIES is empty.
# Add the C++ standard library explicitly so it propagates transitively.
if (ENABLE_FORTRAN)
  include(CheckCXXSourceCompiles)
  set(CMAKE_REQUIRED_LIBRARIES "stdc++")
  check_cxx_source_compiles("int main() { return 0; }" MOAB_HAVE_LIBSTDCXX)
  unset(CMAKE_REQUIRED_LIBRARIES)
  if (MOAB_HAVE_LIBSTDCXX)
    list(APPEND MOAB_ALL_LIBS stdc++)
  endif()
endif()

# Filter MOAB_ALL_LIBS: remove bare directory paths and unrecognized linker
# flags (e.g. -fortranlibs from NVHPC LAPACK) that CMake cannot handle in
# target_link_libraries.  Platform-specific linker syntax such as Apple
# "-framework Accelerate", GNU "-Wl,...", "-Xlinker ...", "-pthread" is
# preserved via the shared keep-pattern table in ResolveCompilerPaths.cmake.
# Add new exceptions there, not here.
include(ResolveCompilerPaths)
filter_link_libraries(MOAB_ALL_LIBS)

include(../config/CleanLibraryList.cmake)
clean_library_list(MOAB_ALL_LIBS)
target_link_libraries(MOAB ${MOAB_ALL_LIBS})

# If using clang-tidy, set the target property so that
# reformatting code does not use full fledged C++11 semantics
# set_property(TARGET MOAB PROPERTY CXX_STANDARD 98)

install(
  TARGETS MOAB
  EXPORT MOABTargets
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
  LIBRARY DESTINATION ${SKBUILD_SUBDIR}${CMAKE_INSTALL_LIBDIR}
  ARCHIVE DESTINATION ${SKBUILD_SUBDIR}${CMAKE_INSTALL_LIBDIR}
  )

list(APPEND MOAB_INSTALL_TARGETS  MOAB)
include(AutoconfHeader)
moab_install_headers(${MOAB_INSTALL_HEADERS})
foreach (header ${MOAB_GENERATED_INSTALL_HEADERS})
    STRING(REGEX REPLACE "^${CMAKE_CURRENT_BINARY_DIR}/" "" relative ${header})
    string(REGEX MATCH "(.*)/" DIR ${relative})
    install(
      FILES ${header}
      DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/${DIR}
      )
endforeach()
