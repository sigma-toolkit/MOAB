/*
 * =====================================================================================
 *
 *       Filename:  TempestOnlineMapIO.cpp
 *
 *    Description:  All I/O implementations related to TempestOnlineMap
 *
 *        Version:  1.0
 *        Created:  02/06/2021 02:35:41
 *
 *         Author:  Vijay S. Mahadevan (vijaysm), mahadevan@anl.gov
 *        Company:  Argonne National Lab
 *
 * =====================================================================================
 */

#include "FiniteElementTools.h"
#include "moab/Remapping/TempestOnlineMap.hpp"
#include "moab/IntxMesh/IntxUtils.hpp"
#include "moab/TupleList.hpp"
#include "moab/Remapping/SharedDofDirectory.hpp"
#include "moab/Remapping/GllRowAssembler.hpp"
#include <algorithm>
#include <iomanip>
#include <iostream>
#include <array>
#include <utility>

#ifdef MOAB_HAVE_NETCDF
#ifdef MOAB_HAVE_NETCDFPAR
#include "netcdfcpp_par.hpp"
#else
#include "netcdfcpp.h"
#endif
#endif

#ifdef MOAB_HAVE_PNETCDF
#include <pnetcdf.h>


#endif

#if defined( MOAB_HAVE_NETCDF ) || defined( MOAB_HAVE_PNETCDF )
// Central NC I/O: read/write SCRIP maps through the runtime dispatch layer, which picks the
// serial-NetCDF / parallel-NetCDF / PnetCDF backend from the detected on-disk format.
#include "MBNcDispatch.hpp"
#define ERR_MBNC( err, msg )                                                      \
    do                                                                            \
    {                                                                             \
        int _mbrc = ( err );                                                      \
        if( _mbrc != NC_NOERR ) { _EXCEPTION1( "MBNcDispatch error: %s", msg ); } \
    } while( 0 )
#endif

#ifdef MOAB_HAVE_MPI

#define MPI_CHK_ERR( err )                                          \
    if( err )                                                       \
    {                                                               \
        std::cout << "MPI Failure. ErrorCode (" << ( err ) << ") "; \
        std::cout << "\nMPI Aborting... \n";                        \
        return moab::MB_FAILURE;                                    \
    }

#ifdef MOAB_HAVE_EIGEN3

// Function to serialize a sparse matrix to disk in text format
template < typename SparseMatrixType >
void moab::TempestOnlineMap::serializeSparseMatrix( const SparseMatrixType& mat, const std::string& filename )
{
    std::ofstream ofs( filename );
    if( !ofs.is_open() )
    {
        std::cerr << "Failed to open file for writing: " << filename << std::endl;
        return;
    }

    // Write matrix dimensions and number of non-zeros
    int rows                             = mat.rows();
    int cols                             = mat.cols();
    typename SparseMatrixType::Index nnz = mat.nonZeros();
    ofs << rows << " " << cols << " " << nnz << "\n";

    // Iterate over non-zero elements
    for( int k = 0; k < mat.outerSize(); ++k )
    {
        for( typename SparseMatrixType::InnerIterator it( mat, k ); it; ++it )
        {
            // int row    = it.row();  // row index
            // int col    = it.col();  // col index (equals k)
            int row    = 1 + this->GetRowGlobalDoF( it.row() );  // row index
            int col    = 1 + this->GetColGlobalDoF( it.col() );  // col index
            auto value = it.value();
            ofs << row << " " << col << " " << value << "\n";
        }
    }
    ofs.close();
}

#endif

#endif  // MOAB_HAVE_MPI

// InitializeCoordinatesFromMeshFV leaves the corner slots past a face's own vertices at 0, which
// is a real point (lon 0, lat 0). Pad them by repeating the last vertex, as SCRIP files do. On
// lat-lon grids TempestRemap already sets the fourth corner of a polar triangle; leave it.
static void pad_vertex_coordinates( const Mesh& mesh, DataArray2D< double >& dVertexLon,
                                    DataArray2D< double >& dVertexLat, bool fLatLon )
{
    const size_t nCols = dVertexLon.GetColumns();
    for( size_t i = 0; i < mesh.faces.size(); i++ )
    {
        const size_t nNodes = mesh.faces[i].edges.size();
        if( nNodes == 0 || nNodes >= nCols ) continue;
        const size_t first = ( fLatLon && nNodes == 3 ) ? 4 : nNodes;
        for( size_t j = first; j < nCols; j++ )
        {
            dVertexLon[i][j] = dVertexLon[i][nNodes - 1];
            dVertexLat[i][j] = dVertexLat[i][nNodes - 1];
        }
    }
}

// InitializeCoordinatesFromMeshFV converts with XYZtoRLL, which takes the latitude as asin(z).
// Near a pole that loses up to ~30 ulp (the error is ulp(z) / cos(lat)), although x and y still
// hold the digits. Recompute the latitudes of the corners, and of the centres (normalised corner
// means, unless the grid is lat-lon), as atan2(z, hypot(x, y)), which is accurate to an ulp or two
// everywhere and needs no normalisation. Points TempestRemap put exactly at a pole are kept.
static void accurate_latitudes( const Mesh& mesh, DataArray1D< double >& dCenterLat, DataArray2D< double >& dVertexLat,
                                bool fLatLon )
{
    const size_t nCols = dVertexLat.GetColumns();
    for( size_t i = 0; i < mesh.faces.size(); i++ )
    {
        const Face& face    = mesh.faces[i];
        const size_t nNodes = face.edges.size();
        double sum[3]       = { 0.0, 0.0, 0.0 };
        for( size_t j = 0; j < nNodes; j++ )
        {
            const Node& node = mesh.nodes[face[j]];
            sum[0] += node.x;
            sum[1] += node.y;
            sum[2] += node.z;
            if( j < nCols && fabs( dVertexLat[i][j] ) < 90.0 )
                dVertexLat[i][j] = atan2( node.z, hypot( node.x, node.y ) ) * 180.0 / M_PI;
        }
        if( !fLatLon && nNodes > 0 && fabs( dCenterLat[i] ) < 90.0 )
            dCenterLat[i] = atan2( sum[2], hypot( sum[0], sum[1] ) ) * 180.0 / M_PI;
    }
}

namespace moab
{

// Read rows [start, start + count) of the cell centres and corners of a SCRIP grid file, in
// degrees, the way TempestRemap's OfflineMap::InitializeDimensionsFromMeshFile does. Collective;
// returns false on every rank if the file is not a SCRIP grid of nGlobal cells.
static bool read_scrip_grid_coordinates( const std::string& gridFile,
#ifdef MOAB_HAVE_MPI
                                         MPI_Comm comm,
#endif
                                         int rank, int size, size_t nGlobal, size_t start, size_t count,
                                         DataArray1D< double >& dCenterLon, DataArray1D< double >& dCenterLat,
                                         DataArray2D< double >& dVertexLon, DataArray2D< double >& dVertexLat,
                                         int& nCorners )
{
    int fileFormat = NCFMT_UNKNOWN;
#ifdef MOAB_HAVE_MPI
    if( rank == 0 ) fileFormat = mbnc_detect_format( gridFile.c_str() );
    MPI_Bcast( &fileFormat, 1, MPI_INT, 0, comm );
#else
    (void)rank;
    fileFormat = mbnc_detect_format( gridFile.c_str() );
#endif
    NcBackend backend = mbnc_choose_backend_for_read( fileFormat, size );
    if( backend == NCB_NONE ) return false;

    int ncid = -1;
#ifdef MOAB_HAVE_MPI
    if( mbnc_open_par( backend, comm, MPI_INFO_NULL, gridFile.c_str(), 0, &ncid ) != NC_NOERR ) return false;
#else
    if( mbnc_open( gridFile.c_str(), 0, &ncid ) != NC_NOERR ) return false;
#endif

    int did;
    size_t gridSize = 0, gridCorners = 0;
    int vids[4] = { -1, -1, -1, -1 };
    const char* names[4] = { "grid_center_lon", "grid_center_lat", "grid_corner_lon", "grid_corner_lat" };
    bool isScrip = mbnc_inq_dimid( ncid, "grid_size", &did ) == NC_NOERR &&
                   mbnc_inq_dimlen( ncid, did, &gridSize ) == NC_NOERR &&
                   mbnc_inq_dimid( ncid, "grid_corners", &did ) == NC_NOERR &&
                   mbnc_inq_dimlen( ncid, did, &gridCorners ) == NC_NOERR && gridSize == nGlobal && gridCorners > 0;
    for( int k = 0; k < 4 && isScrip; k++ )
        isScrip = mbnc_inq_varid( ncid, names[k], &vids[k] ) == NC_NOERR;
    if( !isScrip )
    {
        mbnc_close( ncid );
        return false;
    }

    nCorners = (int)gridCorners;
    dCenterLon.Allocate( count );
    dCenterLat.Allocate( count );
    dVertexLon.Allocate( count, nCorners );
    dVertexLat.Allocate( count, nCorners );
    double dummy  = 0.;  // every rank takes part in the collective reads, even with no rows
    double* dst[4] = { count ? &dCenterLon[0] : &dummy, count ? &dCenterLat[0] : &dummy,
                       count ? &dVertexLon[0][0] : &dummy, count ? &dVertexLat[0][0] : &dummy };
    const size_t start2[2] = { start, 0 }, count2[2] = { count, gridCorners };
    for( int k = 0; k < 4; k++ )
    {
        const bool corner = ( k >= 2 );
        ERR_MBNC( mbnc_get_vara_double( ncid, vids[k], corner ? start2 : &start, corner ? count2 : &count, dst[k] ),
                  names[k] );

        // degrees unless the units say radians, as in TempestRemap
        nc_type type;
        size_t len    = 0;
        bool radians = false;
        if( mbnc_inq_att( ncid, vids[k], "units", &type, &len ) == NC_NOERR && type == NC_CHAR && len > 0 )
        {
            std::string units( len, '\0' );
            if( mbnc_get_att_text( ncid, vids[k], "units", &units[0] ) == NC_NOERR )
                radians = units.compare( 0, 6, "radian" ) == 0;
        }
        if( radians )
        {
            const size_t n = corner ? count * gridCorners : count;
            for( size_t i = 0; i < n; i++ )
                dst[k][i] *= 180.0 / M_PI;
        }
    }
    mbnc_close( ncid );
    return true;
}

// True if every corner computed from the mesh lies within roundoff of one of the corners the
// grid file gives for the same row, i.e. the file rows line up with the map rows.
static bool grid_corners_match( const DataArray2D< double >& meshLon, const DataArray2D< double >& meshLat,
                                const DataArray2D< double >& fileLon, const DataArray2D< double >& fileLat, size_t n )
{
    const double tol2 = 1.e-20;  // squared chord, ~6e-9 degrees
    const size_t nm = meshLon.GetColumns(), nf = fileLon.GetColumns();
    for( size_t i = 0; i < n; i++ )
        for( size_t j = 0; j < nm; j++ )
        {
            double p[3], q[3];
            RLLtoXYZ_Deg( meshLon[i][j], meshLat[i][j], p[0], p[1], p[2] );
            bool found = false;
            for( size_t k = 0; k < nf && !found; k++ )
            {
                RLLtoXYZ_Deg( fileLon[i][k], fileLat[i][k], q[0], q[1], q[2] );
                found = ( p[0] - q[0] ) * ( p[0] - q[0] ) + ( p[1] - q[1] ) * ( p[1] - q[1] ) +
                            ( p[2] - q[2] ) * ( p[2] - q[2] ) <
                        tol2;
            }
            if( !found ) return false;
        }
    return true;
}

}  // namespace moab

// A mesh read from a SCRIP grid carries the grid's cell centres as tags, also after conversion to
// h5m and partitioning; use those for the FV sides rather than the corner means, so that the map's
// xc/yc do not depend on whether the grid was read from the SCRIP file or from a converted mesh.
// All ranks must have them, or the map would mix the two definitions. Collective.
moab::ErrorCode moab::TempestOnlineMap::use_tagged_centres( DataArray1D< double >& dSourceCenterLon,
                                                            DataArray1D< double >& dSourceCenterLat,
                                                            DataArray1D< double >& dTargetCenterLon,
                                                            DataArray1D< double >& dTargetCenterLat )
{
    for( int side = 0; side < 2; side++ )
    {
        if( ( side == 0 ? m_srcDiscType : m_destDiscType ) != DiscretizationType_FV ) continue;
        DataArray1D< double >& cLon = ( side == 0 ? dSourceCenterLon : dTargetCenterLon );
        DataArray1D< double >& cLat = ( side == 0 ? dSourceCenterLat : dTargetCenterLat );
        std::vector< double > tLon, tLat;
        MB_CHK_ERR( m_remapper->GetGridCenters( side == 0 ? Remapper::SourceMesh : Remapper::TargetMesh, tLon, tLat ) );
        int have = ( cLon.GetRows() == 0 || tLon.size() == cLon.GetRows() ) ? 1 : 0;
#ifdef MOAB_HAVE_MPI
        int localHave = have;
        MPI_Allreduce( &localHave, &have, 1, MPI_INT, MPI_MIN, m_pcomm->comm() );
#endif
        if( !have ) continue;
        for( size_t i = 0; i < tLon.size(); i++ )
        {
            cLon[i] = tLon[i];
            cLat[i] = tLat[i];
        }
    }
    return moab::MB_SUCCESS;
}

#ifdef MOAB_HAVE_MPI

int moab::TempestOnlineMap::rearrange_arrays_by_dofs( const std::vector< unsigned int >& gdofmap,
                                                      DataArray1D< double >& vecFaceArea,
                                                      DataArray1D< double >& dCenterLon,
                                                      DataArray1D< double >& dCenterLat,
                                                      DataArray2D< double >& dVertexLon,
                                                      DataArray2D< double >& dVertexLat,
                                                      std::vector< int >& masks,
                                                      unsigned& N,  // will have the local, after
                                                      int nv,
                                                      int& maxdof )
{
    // first decide maxdof, for partitioning
    unsigned int localmax = 0;
    for( unsigned i = 0; i < N; i++ )
        if( gdofmap[i] > localmax ) localmax = gdofmap[i];

    // decide partitioning based on maxdof/size
    MPI_Allreduce( &localmax, &maxdof, 1, MPI_INT, MPI_MAX, m_pcomm->comm() );
    // maxdof is 0 based, so actual number is +1
    // maxdof
    int size_per_task = ( maxdof + 1 ) / size;  // based on this, processor to process dof x is x/size_per_task
    // so we decide to reorder by actual dof, such that task 0 has dofs from [0 to size_per_task), etc
    moab::TupleList tl;
    unsigned numr = 2 * nv + 3;         //  doubles: area, centerlon, center lat, nv (vertex lon, vertex lat)
    tl.initialize( 3, 0, 0, numr, N );  // to proc, dof, then
    tl.enableWriteAccess();

    // populate
    for( unsigned i = 0; i < N; i++ )
    {
        int gdof    = gdofmap[i];
        int to_proc = gdof / size_per_task;
        int mask    = (i >= masks.size() ? 1: masks[i]); // assume mask=1 if size is deficient (typically for SE-FV)
        if( to_proc >= size ) to_proc = size - 1;  // the last ones go to last proc
        int n                  = tl.get_n();
        tl.vi_wr[3 * n]        = to_proc;
        tl.vi_wr[3 * n + 1]    = gdof;
        tl.vi_wr[3 * n + 2]    = mask;
        tl.vr_wr[n * numr]     = vecFaceArea[i];
        tl.vr_wr[n * numr + 1] = dCenterLon[i];
        tl.vr_wr[n * numr + 2] = dCenterLat[i];
        for( int j = 0; j < nv; j++ )
        {
            tl.vr_wr[n * numr + 3 + j]      = dVertexLon[i][j];
            tl.vr_wr[n * numr + 3 + nv + j] = dVertexLat[i][j];
        }
        tl.inc_n();
    }

    // now do the heavy communication
    ( m_pcomm->proc_config().crystal_router() )->gs_transfer( 1, tl, 0 );

    // after communication, on each processor we should have tuples coming in
    // still need to order by global dofs; then rearrange input vectors
    moab::TupleList::buffer sort_buffer;
    sort_buffer.buffer_init( tl.get_n() );
    tl.sort( 1, &sort_buffer );
    // count how many are unique, and collapse
    int nb_unique = 1;
    for( unsigned i = 0; i < tl.get_n() - 1; i++ )
    {
        if( tl.vi_wr[3 * i + 1] != tl.vi_wr[3 * i + 4] ) nb_unique++;
    }
    vecFaceArea.Allocate( nb_unique );
    dCenterLon.Allocate( nb_unique );
    dCenterLat.Allocate( nb_unique );
    dVertexLon.Allocate( nb_unique, nv );
    dVertexLat.Allocate( nb_unique, nv );
    masks.resize( nb_unique );
    int current_size = 1;
    vecFaceArea[0]   = tl.vr_wr[0];
    dCenterLon[0]    = tl.vr_wr[1];
    dCenterLat[0]    = tl.vr_wr[2];
    masks[0]         = tl.vi_wr[2];
    for( int j = 0; j < nv; j++ )
    {
        dVertexLon[0][j] = tl.vr_wr[3 + j];
        dVertexLat[0][j] = tl.vr_wr[3 + nv + j];
    }
    for( unsigned i = 0; i < tl.get_n() - 1; i++ )
    {
        int i1 = i + 1;
        if( tl.vi_wr[3 * i + 1] != tl.vi_wr[3 * i + 4] )
        {
            vecFaceArea[current_size] = tl.vr_wr[i1 * numr];
            dCenterLon[current_size]  = tl.vr_wr[i1 * numr + 1];
            dCenterLat[current_size]  = tl.vr_wr[i1 * numr + 2];
            for( int j = 0; j < nv; j++ )
            {
                dVertexLon[current_size][j] = tl.vr_wr[i1 * numr + 3 + j];
                dVertexLat[current_size][j] = tl.vr_wr[i1 * numr + 3 + nv + j];
            }
            masks[current_size] = tl.vi_wr[3 * i1 + 2];
            current_size++;
        }
        else
        {
            // A DoF reported by several ranks (a CGLL node on a partition boundary). Each rank now
            // sends the COMPLETE nodal area, assembled from every element meeting at the node in
            // a fixed order, so the copies must be identical to the bit. They used to be partial
            // sums added here in arrival order, which is where area_a and frac_a lost their last
            // bit against serial. A mismatch means the assembly upstream is broken, not a
            // rounding curiosity, so it is an error.
            if( vecFaceArea[current_size - 1] != tl.vr_wr[i1 * numr] )
            {
                std::cerr << "[TempestOnlineMap] nodal area of global DoF " << tl.vi_wr[3 * i1 + 1]
                          << " differs between ranks: " << std::setprecision( 17 ) << vecFaceArea[current_size - 1]
                          << " vs " << tl.vr_wr[i1 * numr] << "\n";
                return 1;
            }
        }
    }

    N = current_size;  // or nb_unique, should be the same
    return 0;
}
#endif

///////////////////////////////////////////////////////////////////////////////

/* The nodal area of a continuous-GLL degree of freedom is J(n) = sum over the elements meeting
 * at n of J_e(n). TempestRemap's GenerateUniqueJacobian sums that over the LOCAL mesh, so on a
 * rank it is partial for any node whose other elements live elsewhere; the map writer then
 * added the ranks' partials in whatever order they arrived. Same terms, different grouping:
 * area_a (and frac_a, which divides by it) differed from serial in the last bit on exactly the
 * partition-boundary nodes, while the weights were already identical.
 *
 * This replaces that with the direct-stiffness summation from GllRowAssembler: every element's
 * term is shipped to every rank sharing the node and summed there in ascending element
 * GLOBAL_ID order, so each rank holds the complete sum and all sharers hold the same bits.
 * Serial runs the same code with nothing to exchange. The output is indexed like the local
 * unique-DoF numbering of dataGLLNodes (the writer's convention), via gdofmap.
 */
moab::ErrorCode moab::TempestOnlineMap::AssembleNodalAreas( Remapper::IntersectionContext ctx,
                                                            const DataArray3D< int >& dataGLLNodes,
                                                            const DataArray3D< double >& dataGLLJacobian,
                                                            const std::vector< unsigned >& gdofmap,
                                                            DataArray1D< double >& nodalArea )
{
    const int nP        = dataGLLNodes.GetRows();
    const int nElements = dataGLLNodes.GetSubColumns();

    // local unique-DoF index -> global DoF, for every DoF that any local element touches
    int nLocalDofs = 0;
    for( int p = 0; p < nP; p++ )
        for( int q = 0; q < nP; q++ )
            for( int j = 0; j < nElements; j++ ) nLocalDofs = std::max( nLocalDofs, dataGLLNodes[p][q][j] );
    std::vector< int > gdofs( nLocalDofs, -1 );
    for( int p = 0; p < nP; p++ )
        for( int q = 0; q < nP; q++ )
            for( int j = 0; j < nElements; j++ )
            {
                const int ldof = dataGLLNodes[p][q][j] - 1;
                if( ldof < 0 || (size_t)ldof >= gdofmap.size() || gdofmap[ldof] == UINT_MAX )
                    MB_SET_ERR( MB_FAILURE, "GLL DoF " << ldof << " has no global id; cannot assemble nodal areas" );
                gdofs[ldof] = (int)gdofmap[ldof];
            }

    // the element behind Tempest face j, by GLOBAL_ID -- the ordering key of the sum
    const std::vector< EntityHandle >& elems = m_remapper->GetMeshEntitiesOrdered( ctx );
    if( (int)elems.size() != nElements )
        MB_SET_ERR( MB_FAILURE, "mesh has " << nElements << " faces but " << elems.size() << " ordered entities" );
    std::vector< int > egid( nElements, -1 );
    if( nElements )
        MB_CHK_ERR( m_interface->tag_get_data( m_interface->globalId_tag(), elems.data(), nElements, egid.data() ) );

    SharedDofDirectory dir;
    GllRowAssembler asm_;
    for( int j = 0; j < nElements; j++ )
        for( int p = 0; p < nP; p++ )
            for( int q = 0; q < nP; q++ )
                asm_.add_nodal( gdofs[dataGLLNodes[p][q][j] - 1], egid[j], dataGLLJacobian[p][q][j], p * nP + q );

    std::vector< double > assembled;
#ifdef MOAB_HAVE_MPI
    MB_CHK_ERR( dir.build( gdofs, m_pcomm ) );
    MB_CHK_ERR( asm_.assemble_nodal( dir, m_pcomm, assembled ) );
#else
    MB_CHK_ERR( dir.build( gdofs ) );
    MB_CHK_ERR( asm_.assemble_nodal( dir, assembled ) );
#endif

    nodalArea.Allocate( nLocalDofs );
    for( int ldof = 0; ldof < nLocalDofs; ldof++ ) nodalArea[ldof] = assembled[dir.unique_index( ldof )];
    return moab::MB_SUCCESS;
}

///////////////////////////////////////////////////////////////////////////////

moab::ErrorCode moab::TempestOnlineMap::WriteParallelMap( const std::string& strFilename,
                                                          const std::map< std::string, std::string >& attrMap )
{
    size_t lastindex      = strFilename.find_last_of( "." );
    std::string extension = strFilename.substr( lastindex + 1, strFilename.size() );

    if( m_mimeticEdgeMapGenerated )
    {
        // The H(div)-conforming edge-flux map has no analog for WriteHDF5MapFile's
        // element-indexed tag layout, and is not yet supported in parallel; route it to
        // the dedicated edge-DOF SCRIP writer instead of the usual face-based dispatch.
        if( extension != "nc" )
            MB_CHK_SET_ERR( moab::MB_FAILURE,
                            "The mimetic edge-flux map can only be written in SCRIP (.nc) format" );
        MB_CHK_ERR( this->WriteSCRIPEdgeMapFile( strFilename, attrMap ) );
        return moab::MB_SUCCESS;
    }

    // Write the map file to disk in parallel
    if( extension == "nc" )
    {
#if !defined( MOAB_HAVE_NETCDFPAR ) && !defined( MOAB_HAVE_PNETCDF )
        // Without a parallel SCRIP backend (parallel NetCDF or PnetCDF), the SCRIP writer
        // cannot handle multiple MPI ranks writing to the same file.
        if( this->size > 1 )
        {
#if defined( MOAB_HAVE_HDF5 )
            // Fall back to the HDF5 format with a .h5m extension; the map can be
            // converted to SCRIP format offline if needed.
            std::string h5mFilename = strFilename.substr( 0, lastindex ) + ".h5m";
            if( !this->rank )
            {
                std::cout << "  [WriteParallelMap]: Parallel NetCDF/PnetCDF not available; writing map to "
                          << "HDF5 format (" << h5mFilename << ") instead of SCRIP (.nc)\n";
            }
            MB_CHK_ERR( this->WriteHDF5MapFile( h5mFilename.c_str() ) );
            return moab::MB_SUCCESS;
#else
            MB_CHK_SET_ERR( moab::MB_FAILURE,
                            "Parallel SCRIP write requires NETCDFPAR or PnetCDF; HDF5 fallback unavailable" );
#endif
        }
#endif
        /* Invoke the actual call to write the parallel map to disk in SCRIP format */
        MB_CHK_ERR( this->WriteSCRIPMapFile( strFilename.c_str(), attrMap ) );
    }
    else
    {
        /* Write to the parallel H5M format */
        MB_CHK_ERR( this->WriteHDF5MapFile( strFilename.c_str() ) );
    }

    return moab::MB_SUCCESS;
}

///////////////////////////////////////////////////////////////////////////////

moab::ErrorCode moab::TempestOnlineMap::WriteSCRIPMapFile( const std::string& strFilename,
                                                           const std::map< std::string, std::string >& attrMap )
{
#if !defined( MOAB_HAVE_NETCDF ) && !defined( MOAB_HAVE_PNETCDF )
#error "Cannot enable SCRIP writing without NetCDF or PNetCDF interfaces"
#endif
    // The SCRIP map is written below through the MBNcDispatch layer (mbnc_*), which selects
    // the NetCDF / parallel-NetCDF / PnetCDF backend at runtime from the target format. The
    // file is created only after every buffer is computed (classic define-mode -> data-mode),
    // so nothing is opened here.

    /**
     * Need to get the global maximum of number of vertices per element
     * Key issue is that when calling InitializeCoordinatesFromMeshFV, the allocation for
     *dVertexLon/dVertexLat are made based on the maximum vertices in the current process. However,
     *when writing this out, other processes may have a different size for the same array. This is
     *hence a mess to consolidate in h5mtoscrip eventually.
     **/

    /* Let us compute all relevant data for the current original source mesh on the process */
    DataArray1D< double > vecSourceFaceArea, vecTargetFaceArea;
    DataArray1D< double > dSourceCenterLon, dSourceCenterLat, dTargetCenterLon, dTargetCenterLat;
    DataArray2D< double > dSourceVertexLon, dSourceVertexLat, dTargetVertexLon, dTargetVertexLat;
    if( m_srcDiscType == DiscretizationType_FV || m_srcDiscType == DiscretizationType_PCLOUD )
    {
        this->InitializeCoordinatesFromMeshFV(
            *m_meshInput, dSourceCenterLon, dSourceCenterLat, dSourceVertexLon, dSourceVertexLat,
            ( this->m_remapper->m_source_type == moab::TempestRemapper::RLL ), /* fLatLon = false */
            m_remapper->max_source_edges );
        accurate_latitudes( *m_meshInput, dSourceCenterLat, dSourceVertexLat,
                            this->m_remapper->m_source_type == moab::TempestRemapper::RLL );
        pad_vertex_coordinates( *m_meshInput, dSourceVertexLon, dSourceVertexLat,
                                this->m_remapper->m_source_type == moab::TempestRemapper::RLL );

        vecSourceFaceArea.Allocate( m_meshInput->vecFaceArea.GetRows() );
        for( unsigned i = 0; i < m_meshInput->vecFaceArea.GetRows(); ++i )
            vecSourceFaceArea[i] = m_meshInput->vecFaceArea[i];
    }
    else
    {
        DataArray3D< double > dataGLLJacobianSrc;
        // Node numbering first, coordinates from it second. A discontinuous source numbers its
        // nodes per element (face*nP*nP + p*nP + q, the convention the kernels and the DoF maps
        // use), so the coordinate arrays get one entry per element node, like the DGLL areas;
        // with continuous numbering they had one per unique node and the dimension check below
        // failed for every DGLL map.
        GenerateMetaData( *m_meshInput, m_nDofsPEl_Src, m_bNoBubble, dataGLLNodesSrc, dataGLLJacobianSrc,
                          m_srcDiscType == DiscretizationType_CGLL );
        this->InitializeCoordinatesFromMeshFE( *m_meshInput, m_nDofsPEl_Src, dataGLLNodesSrc, dSourceCenterLon,
                                               dSourceCenterLat, dSourceVertexLon, dSourceVertexLat );

        if( m_srcDiscType == DiscretizationType_CGLL )
        {
            MB_CHK_ERR( this->AssembleNodalAreas( Remapper::SourceMesh, dataGLLNodesSrc, dataGLLJacobianSrc,
                                                  srccol_gdofmap, vecSourceFaceArea ) );
        }
        else
        {
            GenerateDiscontinuousJacobian( dataGLLJacobianSrc, vecSourceFaceArea );
        }
    }

    if( m_destDiscType == DiscretizationType_FV || m_destDiscType == DiscretizationType_PCLOUD )
    {
        this->InitializeCoordinatesFromMeshFV(
            *m_meshOutput, dTargetCenterLon, dTargetCenterLat, dTargetVertexLon, dTargetVertexLat,
            ( this->m_remapper->m_target_type == moab::TempestRemapper::RLL ), /* fLatLon = false */
            m_remapper->max_target_edges );
        accurate_latitudes( *m_meshOutput, dTargetCenterLat, dTargetVertexLat,
                            this->m_remapper->m_target_type == moab::TempestRemapper::RLL );
        pad_vertex_coordinates( *m_meshOutput, dTargetVertexLon, dTargetVertexLat,
                                this->m_remapper->m_target_type == moab::TempestRemapper::RLL );

        vecTargetFaceArea.Allocate( m_meshOutput->vecFaceArea.GetRows() );
        for( unsigned i = 0; i < m_meshOutput->vecFaceArea.GetRows(); ++i )
        {
            vecTargetFaceArea[i] = m_meshOutput->vecFaceArea[i];
        }
    }
    else
    {
        DataArray3D< double > dataGLLJacobianDest;
        GenerateMetaData( *m_meshOutput, m_nDofsPEl_Dest, m_bNoBubble, dataGLLNodesDest, dataGLLJacobianDest,
                          m_destDiscType == DiscretizationType_CGLL );
        this->InitializeCoordinatesFromMeshFE( *m_meshOutput, m_nDofsPEl_Dest, dataGLLNodesDest, dTargetCenterLon,
                                               dTargetCenterLat, dTargetVertexLon, dTargetVertexLat );

        if( m_destDiscType == DiscretizationType_CGLL )
        {
            MB_CHK_ERR( this->AssembleNodalAreas( Remapper::TargetMesh, dataGLLNodesDest, dataGLLJacobianDest,
                                                  row_gdofmap, vecTargetFaceArea ) );
        }
        else
        {
            GenerateDiscontinuousJacobian( dataGLLJacobianDest, vecTargetFaceArea );
        }
    }

    // Map dimensions
    unsigned nA = ( vecSourceFaceArea.GetRows() );
    unsigned nB = ( vecTargetFaceArea.GetRows() );

    std::vector< int > masksA, masksB;
    MB_CHK_SET_ERR( m_remapper->GetIMasks( moab::Remapper::SourceMesh, masksA ), "Trouble getting masks for source" );
    MB_CHK_SET_ERR( m_remapper->GetIMasks( moab::Remapper::TargetMesh, masksB ), "Trouble getting masks for target" );

    // Number of nodes per Face
    int nSourceNodesPerFace = dSourceVertexLon.GetColumns();
    int nTargetNodesPerFace = dTargetVertexLon.GetColumns();

    // if source or target cells have triangles at poles, center of those triangles need to come from
    // the original quad, not from center in 3d, converted to 2d again
    // start copy OnlineMap.cpp tempestremap
    // right now, do this only for source  mesh; copy the logic for target mesh
    for( unsigned i = 0; i < nA; i++ )
    {
        const Face& face = m_meshInput->faces[i];

        int nNodes          = face.edges.size();
        int indexNodeAtPole = -1;
        if( 3 == nNodes )  // check if one node at the poles
        {
            for( int j = 0; j < nNodes; j++ )
                if( fabs( fabs( dSourceVertexLat[i][j] ) - 90.0 ) < 1.0e-12 )
                {
                    indexNodeAtPole = j;
                    break;
                }
        }
        if( indexNodeAtPole < 0 ) continue;  // continue i loop, do nothing
        // recompute center of cell, from 3d data; add one 2 nodes at pole, and average
        int nodeAtPole = face[indexNodeAtPole];  // use the overloaded operator
        Node nodePole  = m_meshInput->nodes[nodeAtPole];
        Node newCenter = nodePole * 2;
        for( int j = 1; j < nNodes; j++ )
        {
            int indexi       = ( indexNodeAtPole + j ) % nNodes;  // nNodes is 3 !
            const Node& node = m_meshInput->nodes[face[indexi]];
            newCenter        = newCenter + node;
        }
        newCenter = newCenter * 0.25;
        newCenter = newCenter.Normalized();

#ifdef VERBOSE
        double iniLon = dSourceCenterLon[i], iniLat = dSourceCenterLat[i];
#endif
        // dSourceCenterLon, dSourceCenterLat
        XYZtoRLL_Deg( newCenter.x, newCenter.y, newCenter.z, dSourceCenterLon[i], dSourceCenterLat[i] );
#ifdef VERBOSE
        std::cout << " modify center of triangle from " << iniLon << " " << iniLat << " to " << dSourceCenterLon[i]
                  << " " << dSourceCenterLat[i] << "\n";
#endif
    }

    MB_CHK_ERR( use_tagged_centres( dSourceCenterLon, dSourceCenterLat, dTargetCenterLon, dTargetCenterLat ) );

    // first move data if in parallel
#if defined( MOAB_HAVE_MPI )
    int max_row_dof, max_col_dof;  // output; arrays will be re-distributed in chunks [maxdof/size]
    // if (size > 1)
    {
        int ierr = rearrange_arrays_by_dofs( srccol_gdofmap, vecSourceFaceArea, dSourceCenterLon, dSourceCenterLat,
                                             dSourceVertexLon, dSourceVertexLat, masksA, nA, nSourceNodesPerFace,
                                             max_col_dof );  // now nA will be close to maxdof/size
        if( ierr != 0 )
        {
            _EXCEPTION1( "Unable to arrange source data %d ", nA );
        }
        // rearrange target data: (nB)
        //
        ierr = rearrange_arrays_by_dofs( row_gdofmap, vecTargetFaceArea, dTargetCenterLon, dTargetCenterLat,
                                         dTargetVertexLon, dTargetVertexLat, masksB, nB, nTargetNodesPerFace,
                                         max_row_dof );  // now nA will be close to maxdof/size
        if( ierr != 0 )
        {
            _EXCEPTION1( "Unable to arrange target data %d ", nB );
        }
    }
#endif

    // Number of non-zeros in the remap matrix operator, counting a row replicated on several
    // sharers once (on its owner)
    int nS = this->NumEmittedNonZeros();

#if defined( MOAB_HAVE_MPI )
    int locbuf[5] = { (int)nA, (int)nB, nS, nSourceNodesPerFace, nTargetNodesPerFace };
    int offbuf[3] = { 0, 0, 0 };
    int globuf[5] = { 0, 0, 0, 0, 0 };
    MPI_Scan( locbuf, offbuf, 3, MPI_INT, MPI_SUM, m_pcomm->comm() );
    MPI_Allreduce( locbuf, globuf, 3, MPI_INT, MPI_SUM, m_pcomm->comm() );
    MPI_Allreduce( &locbuf[3], &globuf[3], 2, MPI_INT, MPI_MAX, m_pcomm->comm() );

    // MPI_Scan is inclusive of data in current rank; modify accordingly.
    offbuf[0] -= nA;
    offbuf[1] -= nB;
    offbuf[2] -= nS;

#else
    int offbuf[3] = { 0, 0, 0 };
    int globuf[5] = { (int)nA, (int)nB, nS, nSourceNodesPerFace, nTargetNodesPerFace };
#endif

    // The centres and corners above are rebuilt from the mesh: centres are corner averages, and
    // corners have been through xyz and vertex merging (which also folds the two pole corners of
    // a lat-lon cell into one). When a side of an FV map comes from a SCRIP grid file, named in
    // domain_a / domain_b, copy that file's values instead, as TempestRemap does. The file row is
    // GLOBAL_ID - 1, the FV DoF, which is also the map row written here at offbuf.
    for( int side = 0; side < 2; side++ )
    {
        if( ( side == 0 ? m_srcDiscType : m_destDiscType ) != DiscretizationType_FV ) continue;
        std::map< std::string, std::string >::const_iterator fit = attrMap.find( side == 0 ? "domain_a" : "domain_b" );
        if( fit == attrMap.end() || fit->second.empty() ) continue;

        const unsigned n           = ( side == 0 ? nA : nB );
        DataArray1D< double >& cLon = ( side == 0 ? dSourceCenterLon : dTargetCenterLon );
        DataArray1D< double >& cLat = ( side == 0 ? dSourceCenterLat : dTargetCenterLat );
        DataArray2D< double >& vLon = ( side == 0 ? dSourceVertexLon : dTargetVertexLon );
        DataArray2D< double >& vLat = ( side == 0 ? dSourceVertexLat : dTargetVertexLat );

        DataArray1D< double > fLon, fLat;
        DataArray2D< double > fvLon, fvLat;
        int nCorners = 0;
        if( !read_scrip_grid_coordinates( fit->second,
#ifdef MOAB_HAVE_MPI
                                          m_pcomm->comm(),
#endif
                                          (int)rank, (int)size, (size_t)globuf[side], (size_t)offbuf[side], n, fLon,
                                          fLat, fvLon, fvLat, nCorners ) )
            continue;

        int aligned = grid_corners_match( vLon, vLat, fvLon, fvLat, n ) ? 1 : 0;
#ifdef MOAB_HAVE_MPI
        int localAligned = aligned;
        MPI_Allreduce( &localAligned, &aligned, 1, MPI_INT, MPI_MIN, m_pcomm->comm() );
#endif
        if( !aligned )
        {
            if( rank == 0 )
                std::cout << "  [WriteParallelMap]: cells of " << fit->second
                          << " do not line up with the map rows; writing coordinates computed from the mesh\n";
            continue;
        }

        cLon.Allocate( n );
        cLat.Allocate( n );
        vLon.Allocate( n, nCorners );
        vLat.Allocate( n, nCorners );
        for( unsigned i = 0; i < n; i++ )
        {
            cLon[i] = fLon[i];
            cLat[i] = fLat[i];
            for( int j = 0; j < nCorners; j++ )
            {
                vLon[i][j] = fvLon[i][j];
                vLat[i][j] = fvLat[i][j];
            }
        }
        ( side == 0 ? nSourceNodesPerFace : nTargetNodesPerFace ) = nCorners;
        globuf[3 + side]                                           = nCorners;
    }

    std::vector< std::string > srcdimNames, tgtdimNames;
    std::vector< int > srcdimSizes, tgtdimSizes;
    {
        if( m_remapper->m_source_type == moab::TempestRemapper::RLL && m_remapper->m_source_metadata.size() )
        {
            srcdimNames.push_back( "lat" );
            srcdimNames.push_back( "lon" );
            srcdimSizes.resize( 2, 0 );
            srcdimSizes[0] = m_remapper->m_source_metadata[0];
            srcdimSizes[1] = m_remapper->m_source_metadata[1];
        }
        else
        {
            srcdimNames.push_back( "num_elem" );
            srcdimSizes.push_back( globuf[0] );
        }

        if( m_remapper->m_target_type == moab::TempestRemapper::RLL && m_remapper->m_target_metadata.size() )
        {
            tgtdimNames.push_back( "lat" );
            tgtdimNames.push_back( "lon" );
            tgtdimSizes.resize( 2, 0 );
            tgtdimSizes[0] = m_remapper->m_target_metadata[0];
            tgtdimSizes[1] = m_remapper->m_target_metadata[1];
        }
        else
        {
            tgtdimNames.push_back( "num_elem" );
            tgtdimSizes.push_back( globuf[1] );
        }
    }

    // Write output dimensions entries
    unsigned nSrcGridDims = ( srcdimSizes.size() );
    unsigned nDstGridDims = ( tgtdimSizes.size() );

    // Write SparseMatrix entries (backend-agnostic: fills vecRow/vecCol/vecS and
    // computes the fractional-coverage arrays dFracA/dFracB via crystal-router comm)
    DataArray1D< int > vecRow( nS );
    DataArray1D< int > vecCol( nS );
    DataArray1D< double > vecS( nS );
    DataArray1D< double > dFracA( nA );
    DataArray1D< double > dFracB( nB );

    moab::TupleList tlValRow, tlValCol;
    unsigned numr = 1;  //
    // value has to be sent to processor row/nB for for fracA and col/nA for fracB
    // vecTargetArea (indexRow ) has to be sent for fracA (index col?)
    // vecTargetFaceArea will have to be sent to col index, with its index !
    // The column travels with the row tuple purely so the fracB accumulation below can be put
    // in (row, col) order: summing in crystal-router arrival order makes frac_b depend on the
    // decomposition at the 1e-13 level.
    tlValRow.initialize( 3, 0, 0, numr, nS );  // to proc(row),  global row, global col, value
    tlValCol.initialize( 3, 0, 0, numr, nS );  // to proc(col),  global row / col, value
    tlValRow.enableWriteAccess();
    tlValCol.enableWriteAccess();
    /*
        dFracA[ col ] += val / vecSourceFaceArea[ col ] * vecTargetFaceArea[ row ];
        dFracB[ row ] += val ;
     */
    int offset = 0;
#if defined( MOAB_HAVE_MPI )
    int nAbase = ( max_col_dof + 1 ) / size;  // it is nA, except last rank ( == size - 1 )
    int nBbase = ( max_row_dof + 1 ) / size;  // it is nB, except last rank ( == size - 1 )
#endif
    for( int i = 0; i < m_weightMatrix.outerSize(); ++i )
    {
        if( !this->IsRowEmitted( i ) ) continue;  // another rank owns this replicated row
        for( WeightMatrix::InnerIterator it( m_weightMatrix, i ); it; ++it )
        {
            vecRow[offset] = 1 + this->GetRowGlobalDoF( it.row() );  // row index
            vecCol[offset] = 1 + this->GetColGlobalDoF( it.col() );  // col index
            vecS[offset]   = it.value();                             // value

#if defined( MOAB_HAVE_MPI )
            {
                // value M(row, col) will contribute to procRow and procCol values for fracA and fracB
                int procRow = ( vecRow[offset] - 1 ) / nBbase;
                if( procRow >= size ) procRow = size - 1;
                int procCol = ( vecCol[offset] - 1 ) / nAbase;
                if( procCol >= size ) procCol = size - 1;
                int nrInd                     = tlValRow.get_n();
                tlValRow.vi_wr[3 * nrInd]     = procRow;
                tlValRow.vi_wr[3 * nrInd + 1] = vecRow[offset] - 1;
                tlValRow.vi_wr[3 * nrInd + 2] = vecCol[offset] - 1;
                tlValRow.vr_wr[nrInd]         = vecS[offset];
                tlValRow.inc_n();
                int ncInd                     = tlValCol.get_n();
                tlValCol.vi_wr[3 * ncInd]     = procCol;
                tlValCol.vi_wr[3 * ncInd + 1] = vecRow[offset] - 1;
                tlValCol.vi_wr[3 * ncInd + 2] = vecCol[offset] - 1;  // this is column
                tlValCol.vr_wr[ncInd]         = vecS[offset];
                tlValCol.inc_n();
            }
#else
            // Without MPI every DoF is local: accumulate the fractions directly, in matrix order.
            // (Left at zero before, so a serial build wrote frac_a = frac_b = 0.)
            dFracA[vecCol[offset] - 1] +=
                vecS[offset] / vecSourceFaceArea[vecCol[offset] - 1] * vecTargetFaceArea[vecRow[offset] - 1];
            dFracB[vecRow[offset] - 1] += vecS[offset];
#endif
            offset++;
        }
    }
#if defined( MOAB_HAVE_MPI )
    // need to send values for their row and col processors, to compute fractions there
    // now do the heavy communication
    ( m_pcomm->proc_config().crystal_router() )->gs_transfer( 1, tlValCol, 0 );
    ( m_pcomm->proc_config().crystal_router() )->gs_transfer( 1, tlValRow, 0 );

    // we have now, for example,  dFracB[ row ] += val ;
    // so we know that on current task, we received tlValRow
    // reminder dFracA[ col ] += val / vecSourceFaceArea[ col ] * vecTargetFaceArea[ row ];
    //          dFracB[ row ] += val ;
    // Sum each row's contributions in ascending (row, col) order -- the order the serial path
    // walks the matrix in -- rather than in the order the tuples happened to arrive.
    {
        std::vector< std::pair< int, unsigned > > byRow( tlValRow.get_n() );
        for( unsigned i = 0; i < tlValRow.get_n(); i++ )
            byRow[i] = std::make_pair( tlValRow.vi_wr[3 * i + 1], i );
        std::sort( byRow.begin(), byRow.end(), [&]( const std::pair< int, unsigned >& a,
                                                    const std::pair< int, unsigned >& b ) {
            if( a.first != b.first ) return a.first < b.first;
            return tlValRow.vi_wr[3 * a.second + 2] < tlValRow.vi_wr[3 * b.second + 2];
        } );
        for( const auto& e : byRow )
        {
            const int localIndexRow = e.first - nBbase * rank;
            assert( localIndexRow >= 0 );
            assert( nB - localIndexRow > 0 );
            dFracB[localIndexRow] += tlValRow.vr_wr[e.second];
        }
    }
    // to compute dFracA we need vecTargetFaceArea[ row ]; we know the row, and we can get the proc we need it from

    std::set< int > neededRows;
    for( unsigned i = 0; i < tlValCol.get_n(); i++ )
    {
        int rRowInd = tlValCol.vi_wr[3 * i + 1];
        neededRows.insert( rRowInd );
        // we need vecTargetFaceAreaGlobal[ rRowInd ]; this exists on proc procRow
    }
    moab::TupleList tgtAreaReq;
    tgtAreaReq.initialize( 2, 0, 0, 0, neededRows.size() );
    tgtAreaReq.enableWriteAccess();
    for( std::set< int >::iterator sit = neededRows.begin(); sit != neededRows.end(); ++sit )
    {
        int neededRow = *sit;
        int procRow   = neededRow / nBbase;
        if( procRow >= size ) procRow = size - 1;
        int nr                       = tgtAreaReq.get_n();
        tgtAreaReq.vi_wr[2 * nr]     = procRow;
        tgtAreaReq.vi_wr[2 * nr + 1] = neededRow;
        tgtAreaReq.inc_n();
    }

    ( m_pcomm->proc_config().crystal_router() )->gs_transfer( 1, tgtAreaReq, 0 );
    // we need to send back the tgtArea corresponding to row
    moab::TupleList tgtAreaInfo;  // load it with tgtArea at row
    tgtAreaInfo.initialize( 2, 0, 0, 1, tgtAreaReq.get_n() );
    tgtAreaInfo.enableWriteAccess();
    for( unsigned i = 0; i < tgtAreaReq.get_n(); i++ )
    {
        int from_proc     = tgtAreaReq.vi_wr[2 * i];
        int row           = tgtAreaReq.vi_wr[2 * i + 1];
        int locaIndexRow  = row - rank * nBbase;
        double areaToSend = vecTargetFaceArea[locaIndexRow];
        // int remoteIndex = tgtAreaReq.vi_wr[3*i + 2] ;

        tgtAreaInfo.vi_wr[2 * i]     = from_proc;  // send back requested info
        tgtAreaInfo.vi_wr[2 * i + 1] = row;
        tgtAreaInfo.vr_wr[i]         = areaToSend;  // this will be tgt area at row
        tgtAreaInfo.inc_n();
    }
    ( m_pcomm->proc_config().crystal_router() )->gs_transfer( 1, tgtAreaInfo, 0 );

    std::map< int, double > areaAtRow;
    for( unsigned i = 0; i < tgtAreaInfo.get_n(); i++ )
    {
        // we have received from proc, value for row !
        int row        = tgtAreaInfo.vi_wr[2 * i + 1];
        areaAtRow[row] = tgtAreaInfo.vr_wr[i];
    }

    // we have now for rows the
    // it is ordered by index, so:
    // now compute reminder dFracA[ col ] += val / vecSourceFaceArea[ col ] * vecTargetFaceArea[ row ];
    // tgtAreaInfo will have at index i the area we need (from row)
    // there should be an easier way :(
    // Same for fracA, in ascending (col, row) order: walking the matrix row-major, as the serial
    // path does, visits each column's contributions with the row index increasing.
    {
        std::vector< std::pair< int, unsigned > > byCol( tlValCol.get_n() );
        for( unsigned i = 0; i < tlValCol.get_n(); i++ )
            byCol[i] = std::make_pair( tlValCol.vi_wr[3 * i + 2], i );
        std::sort( byCol.begin(), byCol.end(), [&]( const std::pair< int, unsigned >& a,
                                                    const std::pair< int, unsigned >& b ) {
            if( a.first != b.first ) return a.first < b.first;
            return tlValCol.vi_wr[3 * a.second + 1] < tlValCol.vi_wr[3 * b.second + 1];
        } );
        for( const auto& e : byCol )
        {
            const unsigned i = e.second;
            const int rRowInd = tlValCol.vi_wr[3 * i + 1];
            const int localColInd = e.first - rank * nAbase;  // < local nA
            auto itMap = areaAtRow.find( rRowInd );
            if( itMap != areaAtRow.end() )
                dFracA[localColInd] += tlValCol.vr_wr[i] / vecSourceFaceArea[localColInd] * itMap->second;
        }
    }

#endif
    // ============ Write the SCRIP map through the MBNcDispatch layer (mbnc_*) ============
    // One code path for every backend (serial NetCDF, parallel NetCDF, PnetCDF). The map is
    // written as classic CDF-5, which both libnetcdf and PnetCDF read. All dimensions,
    // variables and attributes are defined first (classic define-mode), then written
    // collectively with the per-rank hyperslab offsets computed above.
    {
        const int mapFormat  = NCFMT_CLASSIC;
        NcBackend wbackend   = mbnc_choose_backend_for_write( mapFormat, (int)size );
        if( wbackend == NCB_NONE )
            _EXCEPTION1( "No NetCDF backend available to write SCRIP map \"%s\"", strFilename.c_str() );

        int ncid        = -1;
        const int cmode = NC_CLOBBER | NC_64BIT_DATA;  // CDF-5
#ifdef MOAB_HAVE_MPI
        ERR_MBNC( mbnc_create_par( wbackend, m_pcomm->comm(), MPI_INFO_NULL, strFilename.c_str(), cmode, &ncid ),
                  "create map file" );
#else
        ERR_MBNC( mbnc_create( strFilename.c_str(), cmode, &ncid ), "create map file" );
#endif

        // ---- global attributes ----
        for( std::map< std::string, std::string >::const_iterator ait = attrMap.begin(); ait != attrMap.end();
             ++ait )
            ERR_MBNC( mbnc_put_att_text( ncid, NC_GLOBAL, ait->first.c_str(), ait->second.size(), ait->second.c_str() ),
                      "global attribute" );

        // ---- dimensions ----
        int dimSrcRank, dimDstRank, dimNAp, dimNBp, dimNVAp, dimNVBp, dimNSp;
        ERR_MBNC( mbnc_def_dim( ncid, "src_grid_rank", nSrcGridDims, &dimSrcRank ), "def src_grid_rank" );
        ERR_MBNC( mbnc_def_dim( ncid, "dst_grid_rank", nDstGridDims, &dimDstRank ), "def dst_grid_rank" );
        ERR_MBNC( mbnc_def_dim( ncid, "n_a", (size_t)globuf[0], &dimNAp ), "def n_a" );
        ERR_MBNC( mbnc_def_dim( ncid, "n_b", (size_t)globuf[1], &dimNBp ), "def n_b" );
        ERR_MBNC( mbnc_def_dim( ncid, "nv_a", (size_t)globuf[3], &dimNVAp ), "def nv_a" );
        ERR_MBNC( mbnc_def_dim( ncid, "nv_b", (size_t)globuf[4], &dimNVBp ), "def nv_b" );
        ERR_MBNC( mbnc_def_dim( ncid, "n_s", (size_t)globuf[2], &dimNSp ), "def n_s" );

        // ---- variables ----
        int vSrcGridDims, vDstGridDims, vYCA, vYCB, vXCA, vXCB, vYVA, vYVB, vXVA, vXVB, vMaskA, vMaskB, vAreaA, vAreaB,
            vRow, vCol, vS, vFracA, vFracB;
        int d1[1], d2[2];
        d1[0] = dimSrcRank;
        ERR_MBNC( mbnc_def_var( ncid, "src_grid_dims", NC_INT, 1, d1, &vSrcGridDims ), "def src_grid_dims" );
        d1[0] = dimDstRank;
        ERR_MBNC( mbnc_def_var( ncid, "dst_grid_dims", NC_INT, 1, d1, &vDstGridDims ), "def dst_grid_dims" );
        d1[0] = dimNAp;
        ERR_MBNC( mbnc_def_var( ncid, "yc_a", NC_DOUBLE, 1, d1, &vYCA ), "def yc_a" );
        ERR_MBNC( mbnc_def_var( ncid, "xc_a", NC_DOUBLE, 1, d1, &vXCA ), "def xc_a" );
        ERR_MBNC( mbnc_def_var( ncid, "mask_a", NC_INT, 1, d1, &vMaskA ), "def mask_a" );
        ERR_MBNC( mbnc_def_var( ncid, "area_a", NC_DOUBLE, 1, d1, &vAreaA ), "def area_a" );
        ERR_MBNC( mbnc_def_var( ncid, "frac_a", NC_DOUBLE, 1, d1, &vFracA ), "def frac_a" );
        d1[0] = dimNBp;
        ERR_MBNC( mbnc_def_var( ncid, "yc_b", NC_DOUBLE, 1, d1, &vYCB ), "def yc_b" );
        ERR_MBNC( mbnc_def_var( ncid, "xc_b", NC_DOUBLE, 1, d1, &vXCB ), "def xc_b" );
        ERR_MBNC( mbnc_def_var( ncid, "mask_b", NC_INT, 1, d1, &vMaskB ), "def mask_b" );
        ERR_MBNC( mbnc_def_var( ncid, "area_b", NC_DOUBLE, 1, d1, &vAreaB ), "def area_b" );
        ERR_MBNC( mbnc_def_var( ncid, "frac_b", NC_DOUBLE, 1, d1, &vFracB ), "def frac_b" );
        d2[0] = dimNAp;
        d2[1] = dimNVAp;
        ERR_MBNC( mbnc_def_var( ncid, "yv_a", NC_DOUBLE, 2, d2, &vYVA ), "def yv_a" );
        ERR_MBNC( mbnc_def_var( ncid, "xv_a", NC_DOUBLE, 2, d2, &vXVA ), "def xv_a" );
        d2[0] = dimNBp;
        d2[1] = dimNVBp;
        ERR_MBNC( mbnc_def_var( ncid, "yv_b", NC_DOUBLE, 2, d2, &vYVB ), "def yv_b" );
        ERR_MBNC( mbnc_def_var( ncid, "xv_b", NC_DOUBLE, 2, d2, &vXVB ), "def xv_b" );
        d1[0] = dimNSp;
        ERR_MBNC( mbnc_def_var( ncid, "row", NC_INT, 1, d1, &vRow ), "def row" );
        ERR_MBNC( mbnc_def_var( ncid, "col", NC_INT, 1, d1, &vCol ), "def col" );
        ERR_MBNC( mbnc_def_var( ncid, "S", NC_DOUBLE, 1, d1, &vS ), "def S" );

        // ---- variable attributes (reversed grid_dims name ordering preserved) ----
        {
            char szDim[64];
            for( unsigned i = 0; i < srcdimSizes.size(); i++ )
            {
                snprintf( szDim, 64, "name%u", i );
                const std::string& nm = srcdimNames[nSrcGridDims - i - 1];
                ERR_MBNC( mbnc_put_att_text( ncid, vSrcGridDims, szDim, nm.size(), nm.c_str() ), "src_grid_dims name" );
            }
            for( unsigned i = 0; i < tgtdimSizes.size(); i++ )
            {
                snprintf( szDim, 64, "name%u", i );
                const std::string& nm = tgtdimNames[nDstGridDims - i - 1];
                ERR_MBNC( mbnc_put_att_text( ncid, vDstGridDims, szDim, nm.size(), nm.c_str() ), "dst_grid_dims name" );
            }
            const std::string deg( "degrees" );
            const int vdeg[8] = { vYCA, vYCB, vXCA, vXCB, vYVA, vYVB, vXVA, vXVB };
            for( int k = 0; k < 8; k++ )
                ERR_MBNC( mbnc_put_att_text( ncid, vdeg[k], "units", deg.size(), deg.c_str() ), "units" );
            const std::string faName( "fraction of target coverage of source dof" );
            const std::string fbName( "fraction of source coverage of target dof" );
            const std::string unitless( "unitless" );
            ERR_MBNC( mbnc_put_att_text( ncid, vFracA, "name", faName.size(), faName.c_str() ), "frac_a name" );
            ERR_MBNC( mbnc_put_att_text( ncid, vFracA, "units", unitless.size(), unitless.c_str() ), "frac_a units" );
            ERR_MBNC( mbnc_put_att_text( ncid, vFracB, "name", fbName.size(), fbName.c_str() ), "frac_b name" );
            ERR_MBNC( mbnc_put_att_text( ncid, vFracB, "units", unitless.size(), unitless.c_str() ), "frac_b units" );
        }

        ERR_MBNC( mbnc_enddef( ncid ), "enddef" );

        // ---- collective data writes (every rank participates) ----
        size_t sA = (size_t)offbuf[0], cA = (size_t)nA;
        size_t sB = (size_t)offbuf[1], cB = (size_t)nB;
        size_t sS = (size_t)offbuf[2], cS = (size_t)nS;
        double* pYCA   = ( nA > 0 ) ? &dSourceCenterLat[0] : NULL;
        double* pXCA   = ( nA > 0 ) ? &dSourceCenterLon[0] : NULL;
        double* pYCB   = ( nB > 0 ) ? &dTargetCenterLat[0] : NULL;
        double* pXCB   = ( nB > 0 ) ? &dTargetCenterLon[0] : NULL;
        int* pMaskA    = ( nA > 0 ) ? &masksA[0] : NULL;
        int* pMaskB    = ( nB > 0 ) ? &masksB[0] : NULL;
        double* pAreaA = ( nA > 0 ) ? &vecSourceFaceArea[0] : NULL;
        double* pAreaB = ( nB > 0 ) ? &vecTargetFaceArea[0] : NULL;
        double* pFracA = ( nA > 0 ) ? &dFracA[0] : NULL;
        double* pFracB = ( nB > 0 ) ? &dFracB[0] : NULL;
        int* pRow      = ( nS > 0 ) ? &vecRow[0] : NULL;
        int* pCol      = ( nS > 0 ) ? &vecCol[0] : NULL;
        double* pS     = ( nS > 0 ) ? &vecS[0] : NULL;

        ERR_MBNC( mbnc_put_vara_double( ncid, vYCA, &sA, &cA, pYCA ), "put yc_a" );
        ERR_MBNC( mbnc_put_vara_double( ncid, vXCA, &sA, &cA, pXCA ), "put xc_a" );
        ERR_MBNC( mbnc_put_vara_double( ncid, vYCB, &sB, &cB, pYCB ), "put yc_b" );
        ERR_MBNC( mbnc_put_vara_double( ncid, vXCB, &sB, &cB, pXCB ), "put xc_b" );
        ERR_MBNC( mbnc_put_vara_int( ncid, vMaskA, &sA, &cA, pMaskA ), "put mask_a" );
        ERR_MBNC( mbnc_put_vara_int( ncid, vMaskB, &sB, &cB, pMaskB ), "put mask_b" );
        ERR_MBNC( mbnc_put_vara_double( ncid, vAreaA, &sA, &cA, pAreaA ), "put area_a" );
        ERR_MBNC( mbnc_put_vara_double( ncid, vAreaB, &sB, &cB, pAreaB ), "put area_b" );
        ERR_MBNC( mbnc_put_vara_double( ncid, vFracA, &sA, &cA, pFracA ), "put frac_a" );
        ERR_MBNC( mbnc_put_vara_double( ncid, vFracB, &sB, &cB, pFracB ), "put frac_b" );
        ERR_MBNC( mbnc_put_vara_int( ncid, vRow, &sS, &cS, pRow ), "put row" );
        ERR_MBNC( mbnc_put_vara_int( ncid, vCol, &sS, &cS, pCol ), "put col" );
        ERR_MBNC( mbnc_put_vara_double( ncid, vS, &sS, &cS, pS ), "put S" );
        {
            size_t s2A[2] = { (size_t)offbuf[0], 0 }, c2A[2] = { (size_t)nA, (size_t)nSourceNodesPerFace };
            double* pYVA  = ( nA > 0 ) ? &dSourceVertexLat[0][0] : NULL;
            double* pXVA  = ( nA > 0 ) ? &dSourceVertexLon[0][0] : NULL;
            ERR_MBNC( mbnc_put_vara_double( ncid, vYVA, s2A, c2A, pYVA ), "put yv_a" );
            ERR_MBNC( mbnc_put_vara_double( ncid, vXVA, s2A, c2A, pXVA ), "put xv_a" );
            size_t s2B[2] = { (size_t)offbuf[1], 0 }, c2B[2] = { (size_t)nB, (size_t)nTargetNodesPerFace };
            double* pYVB  = ( nB > 0 ) ? &dTargetVertexLat[0][0] : NULL;
            double* pXVB  = ( nB > 0 ) ? &dTargetVertexLon[0][0] : NULL;
            ERR_MBNC( mbnc_put_vara_double( ncid, vYVB, s2B, c2B, pYVB ), "put yv_b" );
            ERR_MBNC( mbnc_put_vara_double( ncid, vXVB, s2B, c2B, pXVB ), "put xv_b" );
        }
        {
            // Small global grid_dims arrays: rank 0 writes the full array, others write 0.
            size_t sg    = 0;
            size_t cgSrc = ( rank == 0 ) ? (size_t)nSrcGridDims : 0;
            size_t cgDst = ( rank == 0 ) ? (size_t)nDstGridDims : 0;
            ERR_MBNC( mbnc_put_vara_int( ncid, vSrcGridDims, &sg, &cgSrc, ( rank == 0 ) ? &srcdimSizes[0] : NULL ),
                      "put src_grid_dims" );
            ERR_MBNC( mbnc_put_vara_int( ncid, vDstGridDims, &sg, &cgDst, ( rank == 0 ) ? &tgtdimSizes[0] : NULL ),
                      "put dst_grid_dims" );
        }

        ERR_MBNC( mbnc_close( ncid ), "close" );
    }



#ifdef VERBOSE
    serializeSparseMatrix( m_weightMatrix, "map_operator_" + std::to_string( rank ) + ".txt" );
#endif
    return moab::MB_SUCCESS;
}

///////////////////////////////////////////////////////////////////////////////

moab::ErrorCode moab::TempestOnlineMap::WriteSCRIPEdgeMapFile( const std::string& strFilename,
                                                                const std::map< std::string, std::string >& attrMap )
{
#if !defined( MOAB_HAVE_NETCDF ) && !defined( MOAB_HAVE_PNETCDF )
#error "Cannot enable SCRIP writing without NetCDF or PNetCDF interfaces"
#endif
    if( !m_mimeticEdgeMapGenerated )
        MB_CHK_SET_ERR( moab::MB_FAILURE,
                        "WriteSCRIPEdgeMapFile requires GenerateMimeticEdgeWeights to have been called first" );

    if( this->size > 1 )
        MB_CHK_SET_ERR( moab::MB_FAILURE,
                        "Writing the mimetic edge-flux map is not yet supported in parallel (nprocs > 1)" );

    const std::vector< moab::EdgeDof >& sourceEdges = m_mimeticSourceTopology.edges();
    const std::vector< moab::EdgeDof >& targetEdges = m_mimeticTargetTopology.edges();
    const size_t nA                                 = sourceEdges.size();
    const size_t nB                                 = targetEdges.size();
    if( nA != static_cast< size_t >( m_mimeticEdgeMap.matrix.cols() ) ||
        nB != static_cast< size_t >( m_mimeticEdgeMap.matrix.rows() ) )
        MB_CHK_SET_ERR( moab::MB_FAILURE,
                        "Mimetic edge topology size does not match the materialized conforming map" );

    // ---- per-edge midpoint/endpoint coordinates (degrees) and arc length ----
    std::vector< double > yc_a( nA ), xc_a( nA ), area_a( nA ), yv_a( 2 * nA ), xv_a( 2 * nA );
    std::vector< double > yc_b( nB ), xc_b( nB ), area_b( nB ), yv_b( 2 * nB ), xv_b( 2 * nB );

    auto fillEdgeArrays = [this]( const std::vector< moab::EdgeDof >& edges, std::vector< double >& yc,
                                  std::vector< double >& xc, std::vector< double >& area, std::vector< double >& yv,
                                  std::vector< double >& xv ) -> moab::ErrorCode {
        for( size_t i = 0; i < edges.size(); ++i )
        {
            const moab::EntityHandle endpoints[2] = { edges[i].low_vertex, edges[i].high_vertex };
            double coords[6];
            MB_CHK_SET_ERR( this->m_interface->get_coords( endpoints, 2, coords ),
                            "Failed to get mimetic edge endpoint coordinates" );
            moab::CartVect low( coords ), high( coords + 3 );
            moab::CartVect lowUnit = low, highUnit = high;
            lowUnit.normalize();
            highUnit.normalize();
            for( int k = 0; k < 2; ++k )
            {
                moab::CartVect unitPoint          = ( k == 0 ) ? lowUnit : highUnit;
                moab::IntxUtils::SphereCoords sc = moab::IntxUtils::cart_to_spherical( unitPoint );
                yv[2 * i + static_cast< size_t >( k )] = sc.lat * 180.0 / M_PI;
                xv[2 * i + static_cast< size_t >( k )] = sc.lon * 180.0 / M_PI;
            }
            moab::CartVect mid = lowUnit + highUnit;
            mid.normalize();
            moab::IntxUtils::SphereCoords midSc = moab::IntxUtils::cart_to_spherical( mid );
            yc[i]                               = midSc.lat * 180.0 / M_PI;
            xc[i]                               = midSc.lon * 180.0 / M_PI;

            area[i] = moab::angle_robust( lowUnit, highUnit );  // arc length (radians), in place of face area
        }
        return moab::MB_SUCCESS;
    };
    MB_CHK_SET_ERR( fillEdgeArrays( sourceEdges, yc_a, xc_a, area_a, yv_a, xv_a ),
                    "Failed to compute source edge coordinate arrays" );
    MB_CHK_SET_ERR( fillEdgeArrays( targetEdges, yc_b, xc_b, area_b, yv_b, xv_b ),
                    "Failed to compute target edge coordinate arrays" );

    // frac = covered length fraction of each edge (1 everywhere when the meshes cover each
    // other completely), mask = 1 where any part of the edge is covered. Same meaning as
    // frac/mask in a cell map, measured along the edge instead of over the cell.
    std::vector< double > fracA( nA, 1.0 ), fracB( nB, 1.0 );
    if( m_mimeticSourceEdgeFractions.size() == nA ) fracA = m_mimeticSourceEdgeFractions;
    if( m_mimeticTargetEdgeFractions.size() == nB ) fracB = m_mimeticTargetEdgeFractions;
    std::vector< int > masksA( nA, 1 ), masksB( nB, 1 );
    int targetWhole = 0, targetPartial = 0, targetUncovered = 0;
    for( size_t i = 0; i < nA; ++i ) masksA[i] = fracA[i] > 0.0 ? 1 : 0;
    for( size_t i = 0; i < nB; ++i )
    {
        masksB[i] = fracB[i] > 0.0 ? 1 : 0;
        if( fracB[i] == 1.0 )
            ++targetWhole;
        else if( fracB[i] > 0.0 )
            ++targetPartial;
        else
            ++targetUncovered;
    }

    // ---- sparse entries are streamed straight from the materialized map (see below);
    //      no full-size row/col/S copies are made ----
    const size_t nS = static_cast< size_t >( m_mimeticEdgeMap.matrix.nonZeros() );

    // ---- write the file through the MBNcDispatch layer ----
    const int mapFormat = NCFMT_CLASSIC;
    NcBackend wbackend   = mbnc_choose_backend_for_write( mapFormat, 1 );
    if( wbackend == NCB_NONE )
        _EXCEPTION1( "No NetCDF backend available to write SCRIP edge map \"%s\"", strFilename.c_str() );

    int ncid        = -1;
    const int cmode = NC_CLOBBER | NC_64BIT_DATA;  // CDF-5
    ERR_MBNC( mbnc_create( strFilename.c_str(), cmode, &ncid ), "create edge map file" );

    // ---- global attributes: the caller's attrMap, with dof_association_a/b hardcoded ----
    for( std::map< std::string, std::string >::const_iterator ait = attrMap.begin(); ait != attrMap.end(); ++ait )
    {
        if( ait->first == "dof_association_a" || ait->first == "dof_association_b" ) continue;
        ERR_MBNC( mbnc_put_att_text( ncid, NC_GLOBAL, ait->first.c_str(), ait->second.size(), ait->second.c_str() ),
                  "global attribute" );
    }
    {
        const std::string edgeAssoc( "edge" );
        ERR_MBNC( mbnc_put_att_text( ncid, NC_GLOBAL, "dof_association_a", edgeAssoc.size(), edgeAssoc.c_str() ),
                  "dof_association_a" );
        ERR_MBNC( mbnc_put_att_text( ncid, NC_GLOBAL, "dof_association_b", edgeAssoc.size(), edgeAssoc.c_str() ),
                  "dof_association_b" );
    }
    // ---- provenance of the truncation / conservation properties of this map ----
    {
        const moab::ConformingMapDiagnostics& d = m_mimeticEdgeMap.diagnostics;
        const double dvals[5]  = { d.relative_truncation_tolerance, d.max_truncation_drop,
                                   d.max_reprojection_correction, d.max_conservation_residual,
                                   d.max_compatibility_residual };
        const char* dnames[5]  = { "mimetic_truncation_tolerance", "mimetic_max_truncation_drop",
                                   "mimetic_max_reprojection_correction", "mimetic_max_conservation_residual",
                                   "mimetic_max_compatibility_residual" };
        for( int k = 0; k < 5; ++k )
            ERR_MBNC( mbnc_put_att_double( ncid, NC_GLOBAL, dnames[k], NC_DOUBLE, 1, &dvals[k] ), dnames[k] );
        const int entriesMax = static_cast< int >( d.max_entries_per_column );
        ERR_MBNC( mbnc_put_att_int( ncid, NC_GLOBAL, "mimetic_entries_per_column_max", NC_INT, 1, &entriesMax ),
                  "mimetic_entries_per_column_max" );
        const int cvals[7]    = { static_cast< int >( m_mimeticConstrainedCells ), targetWhole, targetPartial,
                                  targetUncovered, m_mimeticCoastline ? 1 : 0,
                                  static_cast< int >( m_mimeticNoFluxSourceEdges ),
                                  static_cast< int >( m_mimeticIslandCells ) };
        const char* cnames[7] = { "mimetic_constrained_target_cells", "mimetic_target_edges_covered",
                                  "mimetic_target_edges_partial",     "mimetic_target_edges_uncovered",
                                  "mimetic_coastline",                "mimetic_noflux_source_edges",
                                  "mimetic_unconstrained_island_cells" };
        for( int k = 0; k < 7; ++k )
            ERR_MBNC( mbnc_put_att_int( ncid, NC_GLOBAL, cnames[k], NC_INT, 1, &cvals[k] ), cnames[k] );
    }

    // ---- dimensions ----
    int dimSrcRank, dimDstRank, dimNAp, dimNBp, dimNVAp, dimNVBp, dimNSp;
    ERR_MBNC( mbnc_def_dim( ncid, "src_grid_rank", 1, &dimSrcRank ), "def src_grid_rank" );
    ERR_MBNC( mbnc_def_dim( ncid, "dst_grid_rank", 1, &dimDstRank ), "def dst_grid_rank" );
    ERR_MBNC( mbnc_def_dim( ncid, "n_a", nA, &dimNAp ), "def n_a" );
    ERR_MBNC( mbnc_def_dim( ncid, "n_b", nB, &dimNBp ), "def n_b" );
    ERR_MBNC( mbnc_def_dim( ncid, "nv_a", 2, &dimNVAp ), "def nv_a" );
    ERR_MBNC( mbnc_def_dim( ncid, "nv_b", 2, &dimNVBp ), "def nv_b" );
    ERR_MBNC( mbnc_def_dim( ncid, "n_s", (size_t)nS, &dimNSp ), "def n_s" );

    // ---- variables ----
    int vSrcGridDims, vDstGridDims, vYCA, vYCB, vXCA, vXCB, vYVA, vYVB, vXVA, vXVB, vMaskA, vMaskB, vAreaA, vAreaB,
        vRow, vCol, vS, vFracA, vFracB;
    int d1[1], d2[2];
    d1[0] = dimSrcRank;
    ERR_MBNC( mbnc_def_var( ncid, "src_grid_dims", NC_INT, 1, d1, &vSrcGridDims ), "def src_grid_dims" );
    d1[0] = dimDstRank;
    ERR_MBNC( mbnc_def_var( ncid, "dst_grid_dims", NC_INT, 1, d1, &vDstGridDims ), "def dst_grid_dims" );
    d1[0] = dimNAp;
    ERR_MBNC( mbnc_def_var( ncid, "yc_a", NC_DOUBLE, 1, d1, &vYCA ), "def yc_a" );
    ERR_MBNC( mbnc_def_var( ncid, "xc_a", NC_DOUBLE, 1, d1, &vXCA ), "def xc_a" );
    ERR_MBNC( mbnc_def_var( ncid, "mask_a", NC_INT, 1, d1, &vMaskA ), "def mask_a" );
    ERR_MBNC( mbnc_def_var( ncid, "area_a", NC_DOUBLE, 1, d1, &vAreaA ), "def area_a" );
    ERR_MBNC( mbnc_def_var( ncid, "frac_a", NC_DOUBLE, 1, d1, &vFracA ), "def frac_a" );
    d1[0] = dimNBp;
    ERR_MBNC( mbnc_def_var( ncid, "yc_b", NC_DOUBLE, 1, d1, &vYCB ), "def yc_b" );
    ERR_MBNC( mbnc_def_var( ncid, "xc_b", NC_DOUBLE, 1, d1, &vXCB ), "def xc_b" );
    ERR_MBNC( mbnc_def_var( ncid, "mask_b", NC_INT, 1, d1, &vMaskB ), "def mask_b" );
    ERR_MBNC( mbnc_def_var( ncid, "area_b", NC_DOUBLE, 1, d1, &vAreaB ), "def area_b" );
    ERR_MBNC( mbnc_def_var( ncid, "frac_b", NC_DOUBLE, 1, d1, &vFracB ), "def frac_b" );
    d2[0] = dimNAp;
    d2[1] = dimNVAp;
    ERR_MBNC( mbnc_def_var( ncid, "yv_a", NC_DOUBLE, 2, d2, &vYVA ), "def yv_a" );
    ERR_MBNC( mbnc_def_var( ncid, "xv_a", NC_DOUBLE, 2, d2, &vXVA ), "def xv_a" );
    d2[0] = dimNBp;
    d2[1] = dimNVBp;
    ERR_MBNC( mbnc_def_var( ncid, "yv_b", NC_DOUBLE, 2, d2, &vYVB ), "def yv_b" );
    ERR_MBNC( mbnc_def_var( ncid, "xv_b", NC_DOUBLE, 2, d2, &vXVB ), "def xv_b" );
    d1[0] = dimNSp;
    ERR_MBNC( mbnc_def_var( ncid, "row", NC_INT, 1, d1, &vRow ), "def row" );
    ERR_MBNC( mbnc_def_var( ncid, "col", NC_INT, 1, d1, &vCol ), "def col" );
    ERR_MBNC( mbnc_def_var( ncid, "S", NC_DOUBLE, 1, d1, &vS ), "def S" );

    // ---- variable attributes ----
    {
        const std::string numElem( "num_elem" );
        ERR_MBNC( mbnc_put_att_text( ncid, vSrcGridDims, "name0", numElem.size(), numElem.c_str() ),
                  "src_grid_dims name" );
        ERR_MBNC( mbnc_put_att_text( ncid, vDstGridDims, "name0", numElem.size(), numElem.c_str() ),
                  "dst_grid_dims name" );
        const std::string deg( "degrees" );
        const int vdeg[8] = { vYCA, vYCB, vXCA, vXCB, vYVA, vYVB, vXVA, vXVB };
        for( int k = 0; k < 8; k++ )
            ERR_MBNC( mbnc_put_att_text( ncid, vdeg[k], "units", deg.size(), deg.c_str() ), "units" );
        const std::string arcName( "edge arc length" ), arcUnits( "radians" ), unitless( "unitless" );
        ERR_MBNC( mbnc_put_att_text( ncid, vAreaA, "name", arcName.size(), arcName.c_str() ), "area_a name" );
        ERR_MBNC( mbnc_put_att_text( ncid, vAreaA, "units", arcUnits.size(), arcUnits.c_str() ), "area_a units" );
        ERR_MBNC( mbnc_put_att_text( ncid, vAreaB, "name", arcName.size(), arcName.c_str() ), "area_b name" );
        ERR_MBNC( mbnc_put_att_text( ncid, vAreaB, "units", arcUnits.size(), arcUnits.c_str() ), "area_b units" );
        ERR_MBNC( mbnc_put_att_text( ncid, vFracA, "units", unitless.size(), unitless.c_str() ), "frac_a units" );
        ERR_MBNC( mbnc_put_att_text( ncid, vFracB, "units", unitless.size(), unitless.c_str() ), "frac_b units" );
    }

    ERR_MBNC( mbnc_enddef( ncid ), "enddef" );

    // ---- data writes (single rank, full extent) ----
    size_t sA = 0, cA = nA, sB = 0, cB = nB;
    ERR_MBNC( mbnc_put_vara_double( ncid, vYCA, &sA, &cA, nA ? &yc_a[0] : NULL ), "put yc_a" );
    ERR_MBNC( mbnc_put_vara_double( ncid, vXCA, &sA, &cA, nA ? &xc_a[0] : NULL ), "put xc_a" );
    ERR_MBNC( mbnc_put_vara_double( ncid, vYCB, &sB, &cB, nB ? &yc_b[0] : NULL ), "put yc_b" );
    ERR_MBNC( mbnc_put_vara_double( ncid, vXCB, &sB, &cB, nB ? &xc_b[0] : NULL ), "put xc_b" );
    ERR_MBNC( mbnc_put_vara_int( ncid, vMaskA, &sA, &cA, nA ? &masksA[0] : NULL ), "put mask_a" );
    ERR_MBNC( mbnc_put_vara_int( ncid, vMaskB, &sB, &cB, nB ? &masksB[0] : NULL ), "put mask_b" );
    ERR_MBNC( mbnc_put_vara_double( ncid, vAreaA, &sA, &cA, nA ? &area_a[0] : NULL ), "put area_a" );
    ERR_MBNC( mbnc_put_vara_double( ncid, vAreaB, &sB, &cB, nB ? &area_b[0] : NULL ), "put area_b" );
    ERR_MBNC( mbnc_put_vara_double( ncid, vFracA, &sA, &cA, nA ? &fracA[0] : NULL ), "put frac_a" );
    ERR_MBNC( mbnc_put_vara_double( ncid, vFracB, &sB, &cB, nB ? &fracB[0] : NULL ), "put frac_b" );
    {
        // Stream row/col/S in fixed-size chunks (4M entries = 64 MB of buffers) so the
        // writer never holds three full-size copies of the map.
        const size_t chunk = static_cast< size_t >( 1 ) << 22;
        std::vector< int > rowBuf, colBuf;
        std::vector< double > sBuf;
        rowBuf.reserve( chunk );
        colBuf.reserve( chunk );
        sBuf.reserve( chunk );
        size_t written = 0;
        auto flush     = [&]() {
            if( rowBuf.empty() ) return;
            size_t start = written, count = rowBuf.size();
            ERR_MBNC( mbnc_put_vara_int( ncid, vRow, &start, &count, &rowBuf[0] ), "put row chunk" );
            ERR_MBNC( mbnc_put_vara_int( ncid, vCol, &start, &count, &colBuf[0] ), "put col chunk" );
            ERR_MBNC( mbnc_put_vara_double( ncid, vS, &start, &count, &sBuf[0] ), "put S chunk" );
            written += count;
            rowBuf.clear();
            colBuf.clear();
            sBuf.clear();
        };
        for( Eigen::Index row = 0; row < m_mimeticEdgeMap.matrix.rows(); ++row )
            for( Eigen::SparseMatrix< double, Eigen::RowMajor >::InnerIterator it( m_mimeticEdgeMap.matrix, row ); it;
                 ++it )
            {
                rowBuf.push_back( 1 + static_cast< int >( it.row() ) );
                colBuf.push_back( 1 + static_cast< int >( it.col() ) );
                sBuf.push_back( it.value() );
                if( rowBuf.size() == chunk ) flush();
            }
        flush();
        if( written != nS )
            MB_CHK_SET_ERR( moab::MB_FAILURE, "Wrote " << written << " edge map entries, expected " << nS );
    }
    {
        size_t s2A[2] = { 0, 0 }, c2A[2] = { nA, 2 };
        ERR_MBNC( mbnc_put_vara_double( ncid, vYVA, s2A, c2A, nA ? &yv_a[0] : NULL ), "put yv_a" );
        ERR_MBNC( mbnc_put_vara_double( ncid, vXVA, s2A, c2A, nA ? &xv_a[0] : NULL ), "put xv_a" );
        size_t s2B[2] = { 0, 0 }, c2B[2] = { nB, 2 };
        ERR_MBNC( mbnc_put_vara_double( ncid, vYVB, s2B, c2B, nB ? &yv_b[0] : NULL ), "put yv_b" );
        ERR_MBNC( mbnc_put_vara_double( ncid, vXVB, s2B, c2B, nB ? &xv_b[0] : NULL ), "put xv_b" );
    }
    {
        int srcGridDimVal = static_cast< int >( nA );
        int dstGridDimVal = static_cast< int >( nB );
        size_t sg = 0, cg1 = 1;
        ERR_MBNC( mbnc_put_vara_int( ncid, vSrcGridDims, &sg, &cg1, &srcGridDimVal ), "put src_grid_dims" );
        ERR_MBNC( mbnc_put_vara_int( ncid, vDstGridDims, &sg, &cg1, &dstGridDimVal ), "put dst_grid_dims" );
    }

    ERR_MBNC( mbnc_close( ncid ), "close" );

    return moab::MB_SUCCESS;
}

///////////////////////////////////////////////////////////////////////////////

moab::ErrorCode moab::TempestOnlineMap::WriteHDF5MapFile( const std::string& strOutputFile )
{
    /**
     * Need to get the global maximum of number of vertices per element
     * Key issue is that when calling InitializeCoordinatesFromMeshFV, the allocation for
     *dVertexLon/dVertexLat are made based on the maximum vertices in the current process. However,
     *when writing this out, other processes may have a different size for the same array. This is
     *hence a mess to consolidate in h5mtoscrip eventually.
     **/

    /* Let us compute all relevant data for the current original source mesh on the process */
    DataArray1D< double > vecSourceFaceArea, vecTargetFaceArea;
    DataArray1D< double > dSourceCenterLon, dSourceCenterLat, dTargetCenterLon, dTargetCenterLat;
    DataArray2D< double > dSourceVertexLon, dSourceVertexLat, dTargetVertexLon, dTargetVertexLat;
    if( m_srcDiscType == DiscretizationType_FV || m_srcDiscType == DiscretizationType_PCLOUD )
    {
        this->InitializeCoordinatesFromMeshFV(
            *m_meshInput, dSourceCenterLon, dSourceCenterLat, dSourceVertexLon, dSourceVertexLat,
            ( this->m_remapper->m_source_type == moab::TempestRemapper::RLL ) /* fLatLon = false */,
            m_remapper->max_source_edges );
        accurate_latitudes( *m_meshInput, dSourceCenterLat, dSourceVertexLat,
                            this->m_remapper->m_source_type == moab::TempestRemapper::RLL );
        pad_vertex_coordinates( *m_meshInput, dSourceVertexLon, dSourceVertexLat,
                                this->m_remapper->m_source_type == moab::TempestRemapper::RLL );

        vecSourceFaceArea.Allocate( m_meshInput->vecFaceArea.GetRows() );
        for( unsigned i = 0; i < m_meshInput->vecFaceArea.GetRows(); ++i )
            vecSourceFaceArea[i] = m_meshInput->vecFaceArea[i];
    }
    else
    {
        DataArray3D< double > dataGLLJacobianSrc;
        // Node numbering first, coordinates from it second. A discontinuous source numbers its
        // nodes per element (face*nP*nP + p*nP + q, the convention the kernels and the DoF maps
        // use), so the coordinate arrays get one entry per element node, like the DGLL areas;
        // with continuous numbering they had one per unique node and the dimension check below
        // failed for every DGLL map.
        GenerateMetaData( *m_meshInput, m_nDofsPEl_Src, m_bNoBubble, dataGLLNodesSrc, dataGLLJacobianSrc,
                          m_srcDiscType == DiscretizationType_CGLL );
        this->InitializeCoordinatesFromMeshFE( *m_meshInput, m_nDofsPEl_Src, dataGLLNodesSrc, dSourceCenterLon,
                                               dSourceCenterLat, dSourceVertexLon, dSourceVertexLat );

        if( m_srcDiscType == DiscretizationType_CGLL )
        {
            MB_CHK_ERR( this->AssembleNodalAreas( Remapper::SourceMesh, dataGLLNodesSrc, dataGLLJacobianSrc,
                                                  srccol_gdofmap, vecSourceFaceArea ) );
        }
        else
        {
            GenerateDiscontinuousJacobian( dataGLLJacobianSrc, vecSourceFaceArea );
        }
    }

    if( m_destDiscType == DiscretizationType_FV || m_destDiscType == DiscretizationType_PCLOUD )
    {
        this->InitializeCoordinatesFromMeshFV(
            *m_meshOutput, dTargetCenterLon, dTargetCenterLat, dTargetVertexLon, dTargetVertexLat,
            ( this->m_remapper->m_target_type == moab::TempestRemapper::RLL ) /* fLatLon = false */,
            m_remapper->max_target_edges );
        accurate_latitudes( *m_meshOutput, dTargetCenterLat, dTargetVertexLat,
                            this->m_remapper->m_target_type == moab::TempestRemapper::RLL );
        pad_vertex_coordinates( *m_meshOutput, dTargetVertexLon, dTargetVertexLat,
                                this->m_remapper->m_target_type == moab::TempestRemapper::RLL );

        vecTargetFaceArea.Allocate( m_meshOutput->vecFaceArea.GetRows() );
        for( unsigned i = 0; i < m_meshOutput->vecFaceArea.GetRows(); ++i )
            vecTargetFaceArea[i] = m_meshOutput->vecFaceArea[i];
    }
    else
    {
        DataArray3D< double > dataGLLJacobianDest;
        GenerateMetaData( *m_meshOutput, m_nDofsPEl_Dest, m_bNoBubble, dataGLLNodesDest, dataGLLJacobianDest,
                          m_destDiscType == DiscretizationType_CGLL );
        this->InitializeCoordinatesFromMeshFE( *m_meshOutput, m_nDofsPEl_Dest, dataGLLNodesDest, dTargetCenterLon,
                                               dTargetCenterLat, dTargetVertexLon, dTargetVertexLat );

        if( m_destDiscType == DiscretizationType_CGLL )
        {
            MB_CHK_ERR( this->AssembleNodalAreas( Remapper::TargetMesh, dataGLLNodesDest, dataGLLJacobianDest,
                                                  row_gdofmap, vecTargetFaceArea ) );
        }
        else
        {
            GenerateDiscontinuousJacobian( dataGLLJacobianDest, vecTargetFaceArea );
        }
    }

    MB_CHK_ERR( use_tagged_centres( dSourceCenterLon, dSourceCenterLat, dTargetCenterLon, dTargetCenterLat ) );

    moab::EntityHandle& m_meshOverlapSet = m_remapper->m_overlap_set;
    int tot_src_ents                     = m_remapper->m_source_entities.size();
    int tot_tgt_ents                     = m_remapper->m_target_entities.size();
    int tot_src_size                     = dSourceCenterLon.GetRows();
    int tot_tgt_size                     = dTargetCenterLon.GetRows();
    int tot_vsrc_size                    = dSourceVertexLon.GetRows() * dSourceVertexLon.GetColumns();
    int tot_vtgt_size                    = dTargetVertexLon.GetRows() * dTargetVertexLon.GetColumns();

    const int weightMatNNZ = this->NumEmittedNonZeros();
    moab::Tag tagMapMetaData, tagMapIndexRow, tagMapIndexCol, tagMapValues, srcEleIDs, tgtEleIDs;
    MB_CHK_SET_ERR( m_interface->tag_get_handle( "SMAT_DATA", 13, moab::MB_TYPE_INTEGER, tagMapMetaData,
                                                 moab::MB_TAG_CREAT | moab::MB_TAG_SPARSE ),
                    "Retrieving tag handles failed" );
    MB_CHK_SET_ERR( m_interface->tag_get_handle( "SMAT_ROWS", weightMatNNZ, moab::MB_TYPE_INTEGER, tagMapIndexRow,
                                                 moab::MB_TAG_CREAT | moab::MB_TAG_SPARSE | moab::MB_TAG_VARLEN ),
                    "Retrieving tag handles failed" );
    MB_CHK_SET_ERR( m_interface->tag_get_handle( "SMAT_COLS", weightMatNNZ, moab::MB_TYPE_INTEGER, tagMapIndexCol,
                                                 moab::MB_TAG_CREAT | moab::MB_TAG_SPARSE | moab::MB_TAG_VARLEN ),
                    "Retrieving tag handles failed" );
    MB_CHK_SET_ERR( m_interface->tag_get_handle( "SMAT_VALS", weightMatNNZ, moab::MB_TYPE_DOUBLE, tagMapValues,
                                                 moab::MB_TAG_CREAT | moab::MB_TAG_SPARSE | moab::MB_TAG_VARLEN ),
                    "Retrieving tag handles failed" );
    MB_CHK_SET_ERR( m_interface->tag_get_handle( "SourceGIDS", tot_src_size, moab::MB_TYPE_INTEGER, srcEleIDs,
                                                 moab::MB_TAG_CREAT | moab::MB_TAG_SPARSE | moab::MB_TAG_VARLEN ),
                    "Retrieving tag handles failed" );
    MB_CHK_SET_ERR( m_interface->tag_get_handle( "TargetGIDS", tot_tgt_size, moab::MB_TYPE_INTEGER, tgtEleIDs,
                                                 moab::MB_TAG_CREAT | moab::MB_TAG_SPARSE | moab::MB_TAG_VARLEN ),
                    "Retrieving tag handles failed" );
    moab::Tag srcAreaValues, tgtAreaValues;
    MB_CHK_SET_ERR( m_interface->tag_get_handle( "SourceAreas", tot_src_size, moab::MB_TYPE_DOUBLE, srcAreaValues,
                                                 moab::MB_TAG_CREAT | moab::MB_TAG_SPARSE | moab::MB_TAG_VARLEN ),
                    "Retrieving tag handles failed" );
    MB_CHK_SET_ERR( m_interface->tag_get_handle( "TargetAreas", tot_tgt_size, moab::MB_TYPE_DOUBLE, tgtAreaValues,
                                                 moab::MB_TAG_CREAT | moab::MB_TAG_SPARSE | moab::MB_TAG_VARLEN ),
                    "Retrieving tag handles failed" );
    moab::Tag tagSrcCoordsCLon, tagSrcCoordsCLat, tagTgtCoordsCLon, tagTgtCoordsCLat;
    MB_CHK_SET_ERR( m_interface->tag_get_handle( "SourceCoordCenterLon", tot_src_size, moab::MB_TYPE_DOUBLE,
                                                 tagSrcCoordsCLon,
                                                 moab::MB_TAG_CREAT | moab::MB_TAG_SPARSE | moab::MB_TAG_VARLEN ),
                    "Retrieving tag handles failed" );
    MB_CHK_SET_ERR( m_interface->tag_get_handle( "SourceCoordCenterLat", tot_src_size, moab::MB_TYPE_DOUBLE,
                                                 tagSrcCoordsCLat,
                                                 moab::MB_TAG_CREAT | moab::MB_TAG_SPARSE | moab::MB_TAG_VARLEN ),
                    "Retrieving tag handles failed" );
    MB_CHK_SET_ERR( m_interface->tag_get_handle( "TargetCoordCenterLon", tot_tgt_size, moab::MB_TYPE_DOUBLE,
                                                 tagTgtCoordsCLon,
                                                 moab::MB_TAG_CREAT | moab::MB_TAG_SPARSE | moab::MB_TAG_VARLEN ),
                    "Retrieving tag handles failed" );
    MB_CHK_SET_ERR( m_interface->tag_get_handle( "TargetCoordCenterLat", tot_tgt_size, moab::MB_TYPE_DOUBLE,
                                                 tagTgtCoordsCLat,
                                                 moab::MB_TAG_CREAT | moab::MB_TAG_SPARSE | moab::MB_TAG_VARLEN ),
                    "Retrieving tag handles failed" );
    moab::Tag tagSrcCoordsVLon, tagSrcCoordsVLat, tagTgtCoordsVLon, tagTgtCoordsVLat;
    MB_CHK_SET_ERR( m_interface->tag_get_handle( "SourceCoordVertexLon", tot_vsrc_size, moab::MB_TYPE_DOUBLE,
                                                 tagSrcCoordsVLon,
                                                 moab::MB_TAG_CREAT | moab::MB_TAG_SPARSE | moab::MB_TAG_VARLEN ),
                    "Retrieving tag handles failed" );
    MB_CHK_SET_ERR( m_interface->tag_get_handle( "SourceCoordVertexLat", tot_vsrc_size, moab::MB_TYPE_DOUBLE,
                                                 tagSrcCoordsVLat,
                                                 moab::MB_TAG_CREAT | moab::MB_TAG_SPARSE | moab::MB_TAG_VARLEN ),
                    "Retrieving tag handles failed" );
    MB_CHK_SET_ERR( m_interface->tag_get_handle( "TargetCoordVertexLon", tot_vtgt_size, moab::MB_TYPE_DOUBLE,
                                                 tagTgtCoordsVLon,
                                                 moab::MB_TAG_CREAT | moab::MB_TAG_SPARSE | moab::MB_TAG_VARLEN ),
                    "Retrieving tag handles failed" );
    MB_CHK_SET_ERR( m_interface->tag_get_handle( "TargetCoordVertexLat", tot_vtgt_size, moab::MB_TYPE_DOUBLE,
                                                 tagTgtCoordsVLat,
                                                 moab::MB_TAG_CREAT | moab::MB_TAG_SPARSE | moab::MB_TAG_VARLEN ),
                    "Retrieving tag handles failed" );
    moab::Tag srcMaskValues, tgtMaskValues;
    if( m_iSourceMask.IsAttached() )
    {
        MB_CHK_SET_ERR( m_interface->tag_get_handle( "SourceMask", m_iSourceMask.GetRows(), moab::MB_TYPE_INTEGER,
                                                     srcMaskValues,
                                                     moab::MB_TAG_CREAT | moab::MB_TAG_SPARSE | moab::MB_TAG_VARLEN ),
                        "Retrieving tag handles failed" );
    }
    if( m_iTargetMask.IsAttached() )
    {
        MB_CHK_SET_ERR( m_interface->tag_get_handle( "TargetMask", m_iTargetMask.GetRows(), moab::MB_TYPE_INTEGER,
                                                     tgtMaskValues,
                                                     moab::MB_TAG_CREAT | moab::MB_TAG_SPARSE | moab::MB_TAG_VARLEN ),
                        "Retrieving tag handles failed" );
    }

    std::vector< int > smatrowvals( weightMatNNZ ), smatcolvals( weightMatNNZ );
    std::vector< double > smatvals( weightMatNNZ );
    // const double* smatvals = m_weightMatrix.valuePtr();
    // Loop over the matrix entries and find the max global ID for rows and columns
    for( int k = 0, offset = 0; k < m_weightMatrix.outerSize(); ++k )
    {
        if( !this->IsRowEmitted( k ) ) continue;  // another rank owns this replicated row
        for( moab::TempestOnlineMap::WeightMatrix::InnerIterator it( m_weightMatrix, k ); it; ++it, ++offset )
        {
            smatrowvals[offset] = this->GetRowGlobalDoF( it.row() );
            smatcolvals[offset] = this->GetColGlobalDoF( it.col() );
            smatvals[offset]    = it.value();
        }
    }

    /* Set the global IDs for the DoFs */
    ////
    // col_gdofmap [ col_ldofmap [ 0 : local_ndofs ] ] = GDOF
    // row_gdofmap [ row_ldofmap [ 0 : local_ndofs ] ] = GDOF
    ////
    int maxrow = 0, maxcol = 0;
    std::vector< int > src_global_dofs( tot_src_size ), tgt_global_dofs( tot_tgt_size );
    for( int i = 0; i < tot_src_size; ++i )
    {
        src_global_dofs[i] = srccol_gdofmap[i];
        maxcol             = ( src_global_dofs[i] > maxcol ) ? src_global_dofs[i] : maxcol;
    }

    for( int i = 0; i < tot_tgt_size; ++i )
    {
        tgt_global_dofs[i] = row_gdofmap[i];
        maxrow             = ( tgt_global_dofs[i] > maxrow ) ? tgt_global_dofs[i] : maxrow;
    }

    ///////////////////////////////////////////////////////////////////////////
    // The metadata in H5M file contains the following data:
    //
    //   1. n_a: Total source entities: (number of elements in source mesh)
    //   2. n_b: Total target entities: (number of elements in target mesh)
    //   3. nv_a: Max edge size of elements in source mesh
    //   4. nv_b: Max edge size of elements in target mesh
    //   5. maxrows: Number of rows in remap weight matrix
    //   6. maxcols: Number of cols in remap weight matrix
    //   7. nnz: Number of total nnz in sparse remap weight matrix
    //   8. np_a: The order of the field description on the source mesh: >= 1
    //   9. np_b: The order of the field description on the target mesh: >= 1
    //   10. method_a: The type of discretization for field on source mesh: [0 = FV, 1 = cGLL, 2 =
    //   dGLL]
    //   11. method_b: The type of discretization for field on target mesh: [0 = FV, 1 = cGLL, 2 =
    //   dGLL]
    //   12. conserved: Flag to specify whether the remap operator has conservation constraints: [0,
    //   1]
    //   13. monotonicity: Flags to specify whether the remap operator has monotonicity constraints:
    //   [0, 1, 2]
    //
    ///////////////////////////////////////////////////////////////////////////
    int map_disc_details[6];
    map_disc_details[0] = m_nDofsPEl_Src;
    map_disc_details[1] = m_nDofsPEl_Dest;
    map_disc_details[2] = ( m_srcDiscType == DiscretizationType_FV || m_srcDiscType == DiscretizationType_PCLOUD
                                ? 0
                                : ( m_srcDiscType == DiscretizationType_CGLL ? 1 : 2 ) );
    map_disc_details[3] = ( m_destDiscType == DiscretizationType_FV || m_destDiscType == DiscretizationType_PCLOUD
                                ? 0
                                : ( m_destDiscType == DiscretizationType_CGLL ? 1 : 2 ) );
    map_disc_details[4] = ( m_bConserved ? 1 : 0 );
    map_disc_details[5] = m_iMonotonicity;

#ifdef MOAB_HAVE_MPI
    int loc_smatmetadata[13] = { tot_src_ents,
                                 tot_tgt_ents,
                                 m_remapper->max_source_edges,
                                 m_remapper->max_target_edges,
                                 maxrow + 1,
                                 maxcol + 1,
                                 weightMatNNZ,
                                 map_disc_details[0],
                                 map_disc_details[1],
                                 map_disc_details[2],
                                 map_disc_details[3],
                                 map_disc_details[4],
                                 map_disc_details[5] };
    MB_CHK_SET_ERR( m_interface->tag_set_data( tagMapMetaData, &m_meshOverlapSet, 1, &loc_smatmetadata[0] ),
                    "Setting local tag data failed" );
    int glb_smatmetadata[13] = { 0,
                                 0,
                                 0,
                                 0,
                                 0,
                                 0,
                                 0,
                                 map_disc_details[0],
                                 map_disc_details[1],
                                 map_disc_details[2],
                                 map_disc_details[3],
                                 map_disc_details[4],
                                 map_disc_details[5] };
    int loc_buf[7]           = {
        tot_src_ents, tot_tgt_ents, weightMatNNZ, m_remapper->max_source_edges, m_remapper->max_target_edges,
        maxrow,       maxcol };
    int glb_buf[4] = { 0, 0, 0, 0 };
    MPI_Reduce( &loc_buf[0], &glb_buf[0], 3, MPI_INT, MPI_SUM, 0, m_pcomm->comm() );
    glb_smatmetadata[0] = glb_buf[0];
    glb_smatmetadata[1] = glb_buf[1];
    glb_smatmetadata[6] = glb_buf[2];
    MPI_Reduce( &loc_buf[3], &glb_buf[0], 4, MPI_INT, MPI_MAX, 0, m_pcomm->comm() );
    glb_smatmetadata[2] = glb_buf[0];
    glb_smatmetadata[3] = glb_buf[1];
    glb_smatmetadata[4] = glb_buf[2];
    glb_smatmetadata[5] = glb_buf[3];
#else
    int glb_smatmetadata[13] = { tot_src_ents,
                                 tot_tgt_ents,
                                 m_remapper->max_source_edges,
                                 m_remapper->max_target_edges,
                                 maxrow,
                                 maxcol,
                                 weightMatNNZ,
                                 map_disc_details[0],
                                 map_disc_details[1],
                                 map_disc_details[2],
                                 map_disc_details[3],
                                 map_disc_details[4],
                                 map_disc_details[5] };
#endif
    // These values represent number of rows and columns. So should be 1-based.
    glb_smatmetadata[4]++;
    glb_smatmetadata[5]++;

    if( this->is_root )
    {
        std::cout << "  " << this->rank << "  Writing remap weights with size [" << glb_smatmetadata[4] << " X "
                  << glb_smatmetadata[5] << "] and NNZ = " << glb_smatmetadata[6] << std::endl;
        EntityHandle root_set = 0;
        MB_CHK_SET_ERR( m_interface->tag_set_data( tagMapMetaData, &root_set, 1, &glb_smatmetadata[0] ),
                        "Setting local tag data failed" );
    }

    int dsize;
    const int numval          = weightMatNNZ;
    const void* smatrowvals_d = smatrowvals.data();
    const void* smatcolvals_d = smatcolvals.data();
    const void* smatvals_d    = smatvals.data();
    MB_CHK_SET_ERR( m_interface->tag_set_by_ptr( tagMapIndexRow, &m_meshOverlapSet, 1, &smatrowvals_d, &numval ),
                    "Setting local tag data failed" );
    MB_CHK_SET_ERR( m_interface->tag_set_by_ptr( tagMapIndexCol, &m_meshOverlapSet, 1, &smatcolvals_d, &numval ),
                    "Setting local tag data failed" );
    MB_CHK_SET_ERR( m_interface->tag_set_by_ptr( tagMapValues, &m_meshOverlapSet, 1, &smatvals_d, &numval ),
                    "Setting local tag data failed" );

    /* Set the global IDs for the DoFs */
    const void* srceleidvals_d = src_global_dofs.data();
    const void* tgteleidvals_d = tgt_global_dofs.data();
    dsize                      = src_global_dofs.size();
    MB_CHK_SET_ERR( m_interface->tag_set_by_ptr( srcEleIDs, &m_meshOverlapSet, 1, &srceleidvals_d, &dsize ),
                    "Setting local tag data failed" );
    dsize = tgt_global_dofs.size();
    MB_CHK_SET_ERR( m_interface->tag_set_by_ptr( tgtEleIDs, &m_meshOverlapSet, 1, &tgteleidvals_d, &dsize ),
                    "Setting local tag data failed" );

    /* Set the source and target areas */
    const void* srcareavals_d = vecSourceFaceArea;
    const void* tgtareavals_d = vecTargetFaceArea;
    dsize                     = tot_src_size;
    MB_CHK_SET_ERR( m_interface->tag_set_by_ptr( srcAreaValues, &m_meshOverlapSet, 1, &srcareavals_d, &dsize ),
                    "Setting local tag data failed" );
    dsize = tot_tgt_size;
    MB_CHK_SET_ERR( m_interface->tag_set_by_ptr( tgtAreaValues, &m_meshOverlapSet, 1, &tgtareavals_d, &dsize ),
                    "Setting local tag data failed" );

    /* Set the coordinates for source and target center vertices */
    const void* srccoordsclonvals_d = &dSourceCenterLon[0];
    const void* srccoordsclatvals_d = &dSourceCenterLat[0];
    dsize                           = dSourceCenterLon.GetRows();
    MB_CHK_SET_ERR( m_interface->tag_set_by_ptr( tagSrcCoordsCLon, &m_meshOverlapSet, 1, &srccoordsclonvals_d, &dsize ),
                    "Setting local tag data failed" );
    MB_CHK_SET_ERR( m_interface->tag_set_by_ptr( tagSrcCoordsCLat, &m_meshOverlapSet, 1, &srccoordsclatvals_d, &dsize ),
                    "Setting local tag data failed" );
    const void* tgtcoordsclonvals_d = &dTargetCenterLon[0];
    const void* tgtcoordsclatvals_d = &dTargetCenterLat[0];
    dsize                           = vecTargetFaceArea.GetRows();
    MB_CHK_SET_ERR( m_interface->tag_set_by_ptr( tagTgtCoordsCLon, &m_meshOverlapSet, 1, &tgtcoordsclonvals_d, &dsize ),
                    "Setting local tag data failed" );
    MB_CHK_SET_ERR( m_interface->tag_set_by_ptr( tagTgtCoordsCLat, &m_meshOverlapSet, 1, &tgtcoordsclatvals_d, &dsize ),
                    "Setting local tag data failed" );

    /* Set the coordinates for source and target element vertices */
    const void* srccoordsvlonvals_d = &( dSourceVertexLon[0][0] );
    const void* srccoordsvlatvals_d = &( dSourceVertexLat[0][0] );
    dsize                           = dSourceVertexLon.GetRows() * dSourceVertexLon.GetColumns();
    MB_CHK_SET_ERR( m_interface->tag_set_by_ptr( tagSrcCoordsVLon, &m_meshOverlapSet, 1, &srccoordsvlonvals_d, &dsize ),
                    "Setting local tag data failed" );
    MB_CHK_SET_ERR( m_interface->tag_set_by_ptr( tagSrcCoordsVLat, &m_meshOverlapSet, 1, &srccoordsvlatvals_d, &dsize ),
                    "Setting local tag data failed" );
    const void* tgtcoordsvlonvals_d = &( dTargetVertexLon[0][0] );
    const void* tgtcoordsvlatvals_d = &( dTargetVertexLat[0][0] );
    dsize                           = dTargetVertexLon.GetRows() * dTargetVertexLon.GetColumns();
    MB_CHK_SET_ERR( m_interface->tag_set_by_ptr( tagTgtCoordsVLon, &m_meshOverlapSet, 1, &tgtcoordsvlonvals_d, &dsize ),
                    "Setting local tag data failed" );
    MB_CHK_SET_ERR( m_interface->tag_set_by_ptr( tagTgtCoordsVLat, &m_meshOverlapSet, 1, &tgtcoordsvlatvals_d, &dsize ),
                    "Setting local tag data failed" );

    /* Set the masks for source and target meshes if available */
    if( m_iSourceMask.IsAttached() )
    {
        const void* srcmaskvals_d = m_iSourceMask;
        dsize                     = m_iSourceMask.GetRows();
        MB_CHK_SET_ERR( m_interface->tag_set_by_ptr( srcMaskValues, &m_meshOverlapSet, 1, &srcmaskvals_d, &dsize ),
                        "Setting local tag data failed" );
    }

    if( m_iTargetMask.IsAttached() )
    {
        const void* tgtmaskvals_d = m_iTargetMask;
        dsize                     = m_iTargetMask.GetRows();
        MB_CHK_SET_ERR( m_interface->tag_set_by_ptr( tgtMaskValues, &m_meshOverlapSet, 1, &tgtmaskvals_d, &dsize ),
                        "Setting local tag data failed" );
    }

#ifdef MOAB_HAVE_MPI
    const char* writeOptions = ( this->size > 1 ? "PARALLEL=WRITE_PART" : "" );
#else
    const char* writeOptions = "";
#endif

    // EntityHandle sets[3] = {m_remapper->m_source_set, m_remapper->m_target_set, m_remapper->m_overlap_set};
    EntityHandle sets[1] = { m_remapper->m_overlap_set };
    MB_CHK_ERR( m_interface->write_file( strOutputFile.c_str(), NULL, writeOptions, sets, 1 ) );

#ifdef WRITE_SCRIP_FILE
    sstr.str( "" );
    sstr << ctx.outFilename.substr( 0, lastindex ) << "_" << proc_id << ".nc";
    std::map< std::string, std::string > mapAttributes;
    mapAttributes["Creator"] = "MOAB mbtempest workflow";
    if( !ctx.proc_id ) std::cout << "Writing offline map to file: " << sstr.str() << std::endl;
    this->Write( strOutputFile.c_str(), mapAttributes, NcFile::Netcdf4 );
    sstr.str( "" );
#endif

    return moab::MB_SUCCESS;
}


///////////////////////////////////////////////////////////////////////////////

///////////////////////////////////////////////////////////////////////////////
//
// ReadParallelMap: read a SCRIP-format map file and distribute the sparse matrix
// across MPI ranks. All NetCDF I/O goes through the MBNcDispatch layer (mbnc_*),
// which selects the backend (serial / parallel NetCDF / PnetCDF / buffered) from the
// detected on-disk format; each rank reads a contiguous stripe and the entries are
// then redistributed to their owners (owned_dof_ids) before Eigen assembly.
///////////////////////////////////////////////////////////////////////////////

moab::ErrorCode moab::TempestOnlineMap::ReadParallelMap( const char* strSource,
                                                         const std::vector< int >& owned_dof_ids,
                                                         int arearead,
                                                         std::vector< double >& vecAreaA,
                                                         int& nA,
                                                         std::vector< double >& vecAreaB,
                                                         int& nB,
                                                         const std::vector< int >& src_edge_dof_ids )
{
#if !defined( MOAB_HAVE_NETCDF ) && !defined( MOAB_HAVE_PNETCDF )
#error "Cannot enable SCRIP reading without NetCDF or PNetCDF interfaces"
#endif

    const bool readAreaA = ( 1 == arearead || 3 == arearead );
    const bool readAreaB = ( 2 == arearead || 3 == arearead );
    int nS = 0;

    // =========================================================================
    // Phase 1: Read map dimensions (nA, nB, nS) and sparse matrix data.
    //
    // The read strategy is selected adaptively:
    //   - Serial or buffered read: rank 0 opens the file with serial NcFile,
    //     reads dimensions, and (for buffered mode) scatters data in chunks.
    //   - Direct parallel read: all ranks open the file with PNetCDF or
    //     NETCDFPAR and read their stripe directly.
    // =========================================================================

    std::vector< int > vecRow, vecCol;
    std::vector< double > vecS;
    int localSize = 0;  // number of sparse matrix entries on this rank after read

    // ============ Phase 1: read the map through the MBNcDispatch layer (mbnc_*) ============
    // Detect the on-disk format, let the dispatch pick the backend (serial / parallel NetCDF /
    // PnetCDF / rank-0-buffered), and read a contiguous stripe of the sparse matrix on each
    // rank. row/col/S stripes are redistributed to their owners in Phase 2; area_a/area_b are
    // read as trivial per-rank slices, which is what the downstream aream code expects.
    {
        int fileFormat = NCFMT_UNKNOWN;
#ifdef MOAB_HAVE_MPI
        if( rank == 0 ) fileFormat = mbnc_detect_format( strSource );
        MPI_Bcast( &fileFormat, 1, MPI_INT, 0, m_pcomm->comm() );
#else
        fileFormat = mbnc_detect_format( strSource );
#endif
        NcBackend rbackend = mbnc_choose_backend_for_read( fileFormat, (int)size );
        if( rbackend == NCB_NONE )
            _EXCEPTION1( "Cannot read map file \"%s\": unrecognized format, or NetCDF-4/HDF5 without libnetcdf",
                         strSource );

        int ncid = -1;
#ifdef MOAB_HAVE_MPI
        ERR_MBNC( mbnc_open_par( rbackend, m_pcomm->comm(), MPI_INFO_NULL, strSource, 0, &ncid ), "open map" );
#else
        ERR_MBNC( mbnc_open( strSource, 0, &ncid ), "open map" );
#endif

        // Reject a mimetic edge-flux map read through this path: its rows/columns are
        // unique-edge DOFs, not the element/vertex DOFs this reader (and everything
        // downstream of it) assumes. Absence of the attribute means "face", exactly as
        // every map written before this attribute existed -- so old files keep reading
        // exactly as before.
        for( const char* attName : { "dof_association_a", "dof_association_b" } )
        {
            nc_type attType;
            size_t attLen = 0;
            if( mbnc_inq_att( ncid, NC_GLOBAL, attName, &attType, &attLen ) != NC_NOERR ) continue;
            std::vector< char > attValue( attLen + 1, '\0' );
            ERR_MBNC( mbnc_get_att_text( ncid, NC_GLOBAL, attName, attValue.data() ), "read dof_association" );
            if( std::string( attValue.data(), attLen ) == "edge" )
                MB_CHK_SET_ERR( moab::MB_FAILURE,
                                "Map file \"" << strSource << "\" has " << attName
                                              << "=\"edge\"; it must be read as a mimetic edge-flux map, not "
                                                 "through ReadParallelMap's element/vertex-DOF path" );
        }

        int did     = -1;
        size_t dlen = 0;
        ERR_MBNC( mbnc_inq_dimid( ncid, "n_a", &did ), "inq n_a" );
        ERR_MBNC( mbnc_inq_dimlen( ncid, did, &dlen ), "len n_a" );
        nA = (int)dlen;
        ERR_MBNC( mbnc_inq_dimid( ncid, "n_b", &did ), "inq n_b" );
        ERR_MBNC( mbnc_inq_dimlen( ncid, did, &dlen ), "len n_b" );
        nB = (int)dlen;
        ERR_MBNC( mbnc_inq_dimid( ncid, "n_s", &did ), "inq n_s" );
        ERR_MBNC( mbnc_inq_dimlen( ncid, did, &dlen ), "len n_s" );
        nS = (int)dlen;

        // Contiguous per-rank stripes (last rank takes the remainder).
        localSize          = nS / size;
        size_t offsetRead  = (size_t)rank * (size_t)localSize;
        if( rank == size - 1 ) localSize += nS % size;
        int localSizeA     = nA / size;
        size_t offsetReadA = (size_t)rank * (size_t)localSizeA;
        if( rank == size - 1 ) localSizeA += nA % size;
        int localSizeB     = nB / size;
        size_t offsetReadB = (size_t)rank * (size_t)localSizeB;
        if( rank == size - 1 ) localSizeB += nB % size;

        vecRow.resize( localSize );
        vecCol.resize( localSize );
        vecS.resize( localSize );

        int vid   = -1;
        size_t st = offsetRead, ct = (size_t)localSize;
        ERR_MBNC( mbnc_inq_varid( ncid, "row", &vid ), "inq row" );
        ERR_MBNC( mbnc_get_vara_int( ncid, vid, &st, &ct, localSize ? vecRow.data() : NULL ), "get row" );
        ERR_MBNC( mbnc_inq_varid( ncid, "col", &vid ), "inq col" );
        ERR_MBNC( mbnc_get_vara_int( ncid, vid, &st, &ct, localSize ? vecCol.data() : NULL ), "get col" );
        ERR_MBNC( mbnc_inq_varid( ncid, "S", &vid ), "inq S" );
        ERR_MBNC( mbnc_get_vara_double( ncid, vid, &st, &ct, localSize ? vecS.data() : NULL ), "get S" );

        if( readAreaA )
        {
            vecAreaA.resize( localSizeA );
            size_t sa = offsetReadA, ca = (size_t)localSizeA;
            ERR_MBNC( mbnc_inq_varid( ncid, "area_a", &vid ), "inq area_a" );
            ERR_MBNC( mbnc_get_vara_double( ncid, vid, &sa, &ca, localSizeA ? vecAreaA.data() : NULL ), "get area_a" );
        }
        if( readAreaB )
        {
            vecAreaB.resize( localSizeB );
            size_t sb = offsetReadB, cb = (size_t)localSizeB;
            ERR_MBNC( mbnc_inq_varid( ncid, "area_b", &vid ), "inq area_b" );
            ERR_MBNC( mbnc_get_vara_double( ncid, vid, &sb, &cb, localSizeB ? vecAreaB.data() : NULL ), "get area_b" );
        }

        ERR_MBNC( mbnc_close( ncid ), "close" );
    }

    // =========================================================================
    // Phase 2: Redistribute sparse matrix entries to their final owning ranks.
    //
    // After Phase 1, each rank holds a portion of the sparse matrix entries
    // (either its owned rows from the buffered read, or a stripe from the
    // direct parallel read). The rows/cols are still 1-based (SCRIP format).
    //
    // This phase uses TupleList-based crystal router communication to send
    // entries to the rank that owns each row (trivial nB/size partitioning),
    // and optionally a second redistribution based on owned_dof_ids.
    // =========================================================================

#ifdef MOAB_HAVE_EIGEN3

    typedef Eigen::Triplet< double > Triplet;
    std::vector< Triplet > tripletList;

#ifdef MOAB_HAVE_MPI
    if( size > 1 )
    {
        // Trivial row partitioning for redistribution
        const int nPerPart = nB / size;

        moab::TupleList* tl = new moab::TupleList;
        unsigned numr       = 1;
        tl->initialize( 3, 0, 0, numr, localSize );  // to_proc, row, col, value
        tl->enableWriteAccess();

        for( int i = 0; i < localSize; i++ )
        {
            int rowval  = vecRow[i] - 1;  // convert from 1-based (SCRIP) to 0-based
            int colval  = vecCol[i] - 1;
            int to_proc = rowval / nPerPart;
            if( to_proc >= size ) to_proc = size - 1;

            int n                = tl->get_n();
            tl->vi_wr[3 * n]     = to_proc;
            tl->vi_wr[3 * n + 1] = rowval;
            tl->vi_wr[3 * n + 2] = colval;
            tl->vr_wr[n]         = vecS[i];
            tl->inc_n();
        }

        // Crystal router: redistribute entries by row ownership
        ( m_pcomm->proc_config().crystal_router() )->gs_transfer( 1, *tl, 0 );

        if( owned_dof_ids.size() > 0 )
        {
            // we need to send desired dof to the rendezvous point
            moab::TupleList tl_re;                                 //
            tl_re.initialize( 2, 0, 0, 0, owned_dof_ids.size() );  // to proc, value
            tl_re.enableWriteAccess();
            // send first to rendez_vous point, decided by trivial partitioning

            for( size_t i = 0; i < owned_dof_ids.size(); i++ )
            {
                int to_proc = -1;
                int dof_val = owned_dof_ids[i] - 1;  // dofs are 1 based in the file, partition from 0 ?
                to_proc     = dof_val / nPerPart;
                if( to_proc == size ) to_proc = size - 1;

                int n                  = tl_re.get_n();
                tl_re.vi_wr[2 * n]     = to_proc;
                tl_re.vi_wr[2 * n + 1] = dof_val;

                tl_re.inc_n();
            }
            ( m_pcomm->proc_config().crystal_router() )->gs_transfer( 1, tl_re, 0 );
            // now we know in tl_re where do we need to send back dof_val
            moab::TupleList::buffer sort_buffer;
            sort_buffer.buffer_init( tl_re.get_n() );
            tl_re.sort( 1, &sort_buffer );  // so now we order by value

            //sort_buffer.buffer_init( tl->get_n() );

            std::map< int, int > startDofIndex, endDofIndex;  // indices in tl_re for values we want
            int dofVal = -1;
            if( tl_re.get_n() > 0 )
            {
                dofVal = tl_re.vi_rd[1];  // first dof val on this rank  tl_re.vi_rd[2 * 0 + 1];

                startDofIndex[dofVal] = 0;
                endDofIndex[dofVal]   = 0;  // start and end
                for( unsigned k = 1; k < tl_re.get_n(); k++ )
                {
                    int newDof = tl_re.vi_rd[2 * k + 1];
                    if( dofVal == newDof )
                    {
                        endDofIndex[dofVal] = k;  // increment by 1 actually
                    }
                    else
                    {
                        dofVal                = newDof;
                        startDofIndex[dofVal] = k;
                        endDofIndex[dofVal]   = k;
                    }
                }
            }
            // basically, for each value we are interested in, index in tl_re with those values are
            // tl_re.vi_rd[2*startDofIndex+1] == valDof == tl_re.vi_rd[2*endDofIndex+1]
            // so now we have ordered
            // tl_re shows to what proc do we need to send the tuple (row, col, val)
            moab::TupleList* tl_back = new moab::TupleList;
            unsigned numr            = 1;  //
            // One copy of every entry per rank that asked for its DoF. A finite-volume row has
            // one requester; a continuous-GLL node on a partition boundary is requested by every
            // rank sharing it, and TupleList::inc_n() does not check the bound.
            size_t nBack = 0;
            for( unsigned k = 0; k < tl->get_n(); k++ )
            {
                auto sit = startDofIndex.find( tl->vi_rd[3 * k + 1] );
                if( sit != startDofIndex.end() ) nBack += endDofIndex[sit->first] - sit->second + 1;
            }
            // to proc, row, col, owned, value. A row several ranks requested (a continuous-GLL
            // target node shared between them) goes to each of them; the lowest requesting rank
            // owns it, so a later write or global check counts it once.
            tl_back->initialize( 4, 0, 0, numr, std::max< size_t >( 1, nBack ) );
            tl_back->enableWriteAccess();
            // now loop over tl and tl_re to see where to send
            // form the new tuple, which will contain the desired dofs per task, per row or column distribution

            for( unsigned k = 0; k < tl->get_n(); k++ )
            {
                int valDof = tl->vi_rd[3 * k + 1];  // 1 for row, 2 for column // first value, it should be
                if( startDofIndex.find( valDof ) == startDofIndex.end() ) continue;
                int minProc = size;
                for( int ire = startDofIndex[valDof]; ire <= endDofIndex[valDof]; ire++ )
                    minProc = std::min( minProc, tl_re.vi_rd[2 * ire] );
                for( int ire = startDofIndex[valDof]; ire <= endDofIndex[valDof]; ire++ )
                {
                    int to_proc               = tl_re.vi_rd[2 * ire];
                    int n                     = tl_back->get_n();
                    tl_back->vi_wr[4 * n]     = to_proc;
                    tl_back->vi_wr[4 * n + 1] = tl->vi_rd[3 * k + 1];  // row
                    tl_back->vi_wr[4 * n + 2] = tl->vi_rd[3 * k + 2];  // col
                    tl_back->vi_wr[4 * n + 3] = ( to_proc == minProc ? 1 : 0 );
                    tl_back->vr_wr[n]         = tl->vr_rd[k];
                    tl_back->inc_n();
                }
            }

            // now communicate to the desired tasks:
            ( m_pcomm->proc_config().crystal_router() )->gs_transfer( 1, *tl_back, 0 );

            tl_re.reset();  // clear memory, although this will go out of scope
            tl->reset();
            delete tl;      // free the heap-allocated original TupleList before reassign
            tl = tl_back;
        }

        // set of row and col used on this task
        std::set< int > rowSet;
        std::set< int > colSet;
        // populate the sparsematrix, using rowMap and colMap
        // tl has 3 ints per tuple when no redistribution happened, 4 (with the owned flag) after it
        unsigned tw, tl_ml, tl_mul, tl_mr;
        tl->getTupleSize( tw, tl_ml, tl_mul, tl_mr );
        std::map< int, char > rowOwnedOfGid;
        int n = tl->get_n();
        for( int i = 0; i < n; i++ )
        {
            const int vecRowValue = tl->vi_wr[tw * i + 1];
            const int vecColValue = tl->vi_wr[tw * i + 2];
            rowSet.insert( vecRowValue );
            colSet.insert( vecColValue );
            if( tw > 3 ) rowOwnedOfGid[vecRowValue] = (char)tl->vi_wr[tw * i + 3];
        }
        int index = 0;
        row_gdofmap.resize( rowSet.size() );
        for( auto setIt : rowSet )
        {
            row_gdofmap[index] = setIt;
            rowMap[setIt]      = index++;
        }
        m_nTotDofs_Dest = index;
        index           = 0;
        col_gdofmap.resize( colSet.size() );
        for( auto setIt : colSet )
        {
            col_gdofmap[index] = setIt;
            colMap[setIt]      = index++;
        }
        m_nTotDofs_SrcCov = index;

        tripletList.reserve( n );
        for( int i = 0; i < n; i++ )
        {
            const int vecRowValue = tl->vi_wr[tw * i + 1];
            const int vecColValue = tl->vi_wr[tw * i + 2];
            double value          = tl->vr_wr[i];
            tripletList.emplace_back( rowMap[vecRowValue], colMap[vecColValue], value );
        }
        tl->reset();
        // The ownership mask is set only when some row here belongs to another rank; an FV
        // target never shares a row and leaves the mask empty, as before.
        m_rowOwned.clear();
        bool anyForeign = false;
        for( const auto& kv : rowOwnedOfGid ) anyForeign = anyForeign || !kv.second;
        if( anyForeign )
        {
            m_rowOwned.assign( m_nTotDofs_Dest, 1 );
            for( const auto& kv : rowOwnedOfGid ) m_rowOwned[rowMap[kv.first]] = kv.second;
        }
        delete tl;  // free the heap-allocated TupleList (paired with new at line 1455 / re-pointed from tl_back)
    }
    else
#endif
    {
        // set of row and col used on this task
        std::set< int > rowSet;
        std::set< int > colSet;
        // populate the sparsematrix, using rowMap and colMap
        for( int i = 0; i < nS; i++ )
        {
            const int vecRowValue = vecRow[i] - 1;
            const int vecColValue = vecCol[i] - 1;
            rowSet.insert( vecRowValue );
            colSet.insert( vecColValue );
        }

        int index = 0;
        row_gdofmap.resize( rowSet.size() );
        for( auto setIt : rowSet )
        {
            row_gdofmap[index] = setIt;
            rowMap[setIt]      = index++;
        }
        m_nTotDofs_Dest = index;
        index           = 0;
        col_gdofmap.resize( colSet.size() );
        for( auto setIt : colSet )
        {
            col_gdofmap[index] = setIt;
            colMap[setIt]      = index++;
        }
        m_nTotDofs_SrcCov = index;

        tripletList.reserve( nS );
        for( int i = 0; i < nS; i++ )
        {
            const int vecRowValue = vecRow[i] - 1;  // the rows, cols are 1 based in the file
            const int vecColValue = vecCol[i] - 1;  // sparse matrix will be 0 based
            double value          = vecS[i];
            tripletList.emplace_back( rowMap[vecRowValue], colMap[vecColValue], value );
        }
    }

    m_weightMatrix.resize( m_nTotDofs_Dest, m_nTotDofs_SrcCov );
    m_rowVector.resize( m_nTotDofs_Dest );
    m_colVector.resize( m_nTotDofs_SrcCov );
    m_nTotDofs_Src = m_nTotDofs_SrcCov;  // do we need both?
    // Preserve the map file's global source-DoF count (n_a) so the migration
    // can tell a masked source mesh (fewer cells than n_a -> drop is BfB-safe)
    // from a complete one (== n_a but a column missing -> real error).
    m_nTotDofs_SrcGlobal = nA;
    m_weightMatrix.setFromTriplets( tripletList.begin(), tripletList.end() );
    this->InvalidateApplyPlan();
    // Reset the source and target data first
    m_rowVector.setZero();
    m_colVector.setZero();
#ifdef VERBOSE
    serializeSparseMatrix( m_weightMatrix, "map_operator_" + std::to_string( rank ) + ".txt" );
#endif
// #ifdef MOAB_HAVE_EIGEN3
#endif
    // TODO: make this flexible and read the order from map with help of metadata
    m_nDofsPEl_Src  = 1;  // always assume FV-FV maps are read from file
    m_nDofsPEl_Dest = 1;  // always assume FV-FV maps are read from file

    // Process source edge DoFs if provided
    if( !src_edge_dof_ids.empty() )
    {
        // Store source edge DoFs for later use in edge-based mapping
        m_src_edge_gdofmap.resize( src_edge_dof_ids.size() );
        std::copy( src_edge_dof_ids.begin(), src_edge_dof_ids.end(), m_src_edge_gdofmap.begin() );

        // Create edge DoF to local index mapping
        m_src_edge_dof_to_local.clear();
        for( size_t i = 0; i < m_src_edge_gdofmap.size(); ++i )
        {
            m_src_edge_dof_to_local[m_src_edge_gdofmap[i]] = i;
        }

        m_nSrcEdgeDofs = src_edge_dof_ids.size();
    }
    else
    {
        m_nSrcEdgeDofs = 0;
        m_src_edge_gdofmap.clear();
        m_src_edge_dof_to_local.clear();
    }

    return moab::MB_SUCCESS;
}

///////////////////////////////////////////////////////////////////////////////
