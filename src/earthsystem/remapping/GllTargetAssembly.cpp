/*
 * GllTargetAssembly.cpp
 *
 *   The two pieces of machinery a GLL (spectral-element) *target* needs to give the same map
 *   on any number of ranks as on one:
 *
 *   1. ExchangeGhostPiecePayload -- the FV->GLL and GLL->GLL kernels sample the TARGET basis at
 *      the quadrature points of every overlap piece, so a piece whose target element lives on
 *      another rank (a "ghost piece", vecTargetFaceIx < 0, present locally because
 *      AugmentOverlapSet ships every piece of a source cell that straddles the partition
 *      boundary) cannot be integrated locally. The per-source-cell consistency/conservation
 *      correction sums over ALL pieces of the cell, so without the ghost pieces' integrals it is
 *      incomplete on every rank that holds a straddling cell, and every weight touching that cell
 *      differs from serial. Each rank integrates the pieces of its own targets and ships the
 *      result to every other holder of the source cell; the receiver matches them to its ghost
 *      pieces by (source GID, target GID, geometry key).
 *
 *   2. EmitAssembledGllRows -- direct-stiffness summation of the element-local rows onto
 *      continuous-GLL nodes via GllRowAssembler, in ascending element GLOBAL_ID order. Every
 *      rank sharing a node receives the same assembled row and writes it into the sparse matrix
 *      before the Eigen copy is built; the owner mask only selects who writes it to a file.
 *      Columns a rank has never seen (source DoFs a neighbour's element brought into the row)
 *      are appended to the column DoF map, and ExtendCoverageForAssembledRows() then migrates
 *      the source cells carrying them into the coverage once, so the apply is purely local.
 */

#include "moab/earthsystem/remapping/TempestOnlineMap.hpp"
#include "moab/earthsystem/remapping/SharedDofDirectory.hpp"
#include "moab/earthsystem/remapping/GllRowAssembler.hpp"
#include "moab/TupleList.hpp"
#ifdef MOAB_HAVE_MPI
#include "moab/gs.hpp"
#endif

#include <algorithm>
#include <array>
#include <map>
#include <set>
#include <tuple>

namespace
{
// Canonical geometric key of an overlap polygon: its lexicographically smallest vertex. Two
// pieces can share both parent GIDs (a source and a target cell meeting in two disjoint
// polygons), and the intersection geometry is bitwise identical on every rank, so this
// separates them identically everywhere.
std::array< double, 3 > piece_geom_key( const Mesh& overlap, size_t ix )
{
    const Face& f = overlap.faces[ix];
    std::array< double, 3 > best{ overlap.nodes[f[0]].x, overlap.nodes[f[0]].y, overlap.nodes[f[0]].z };
    for( size_t k = 1; k < f.edges.size(); ++k )
    {
        const Node& n = overlap.nodes[f[k]];
        std::array< double, 3 > c{ n.x, n.y, n.z };
        if( c < best ) best = c;
    }
    return best;
}
}  // namespace

moab::ErrorCode moab::TempestOnlineMap::ExchangeGhostPiecePayload( int L, std::vector< double >& payload )
{
    const size_t nPieces = m_meshOverlap->faces.size();
    if( payload.size() != nPieces * (size_t)L )
        MB_SET_ERR( MB_FAILURE, "payload has " << payload.size() << " values, expected " << nPieces * L );
#ifndef MOAB_HAVE_MPI
    return MB_SUCCESS;
#else
    if( !m_pcomm || m_pcomm->size() <= 1 ) return MB_SUCCESS;

    // Ghost pieces present locally; nothing to receive if there are none anywhere.
    std::vector< size_t > ghost;
    for( size_t i = 0; i < nPieces; ++i )
        if( m_meshOverlap->vecTargetFaceIx[i] < 0 ) ghost.push_back( i );
    int anyGhost = ghost.empty() ? 0 : 1, anyGhostGlobal = 0;
    MPI_Allreduce( &anyGhost, &anyGhostGlobal, 1, MPI_INT, MPI_MAX, m_pcomm->comm() );
    if( !anyGhostGlobal ) return MB_SUCCESS;

    // Parent GIDs of every piece, from the overlap entities' tags.
    const std::vector< EntityHandle >& ovOrdered = m_remapper->GetMeshEntitiesOrdered( Remapper::OverlapMesh );
    if( ovOrdered.size() != nPieces )
        MB_SET_ERR( MB_FAILURE, "overlap mesh has " << nPieces << " faces but " << ovOrdered.size()
                                                    << " ordered entities" );
    Tag srcParentTag, tgtParentTag;
    MB_CHK_ERR( m_interface->tag_get_handle( "SourceParent", srcParentTag ) );
    MB_CHK_ERR( m_interface->tag_get_handle( "TargetParent", tgtParentTag ) );
    std::vector< int > srcGID( nPieces ), tgtGID( nPieces );
    if( nPieces )
    {
        MB_CHK_ERR( m_interface->tag_get_data( srcParentTag, ovOrdered.data(), nPieces, srcGID.data() ) );
        MB_CHK_ERR( m_interface->tag_get_data( tgtParentTag, ovOrdered.data(), nPieces, tgtGID.data() ) );
    }

    // Which ranks hold each coverage source cell: a directory over the coverage GLOBAL_IDs.
    const std::vector< EntityHandle >& covOrdered = m_remapper->GetMeshEntitiesOrdered( Remapper::CoveringMesh );
    std::vector< int > covGID( covOrdered.size() );
    if( !covOrdered.empty() )
        MB_CHK_ERR( m_interface->tag_get_data( m_interface->globalId_tag(), covOrdered.data(), covOrdered.size(),
                                               covGID.data() ) );
    SharedDofDirectory covDir;
    MB_CHK_ERR( covDir.build( covGID, m_pcomm ) );
    const std::vector< int >& covUnique = covDir.unique_gdofs();
    auto cov_iu = [&]( int gid ) -> int {
        auto it = std::lower_bound( covUnique.begin(), covUnique.end(), gid );
        return ( it == covUnique.end() || *it != gid ) ? -1 : (int)( it - covUnique.begin() );
    };

    // Send each locally integrated piece of a shared source cell to every other holder. The
    // list is sized in a counting pass: TupleList::resize() reallocates the buffers without
    // refreshing the *_wr pointers, so growing while writing through them is a use-after-free.
    const int rank = m_pcomm->rank();
    size_t nTuples = 0;
    for( size_t i = 0; i < nPieces; ++i )
    {
        if( m_meshOverlap->vecTargetFaceIx[i] < 0 ) continue;
        const int iu = cov_iu( srcGID[i] );
        if( iu < 0 || !covDir.is_shared( iu ) ) continue;
        nTuples += covDir.num_sharers( iu ) - 1;
    }
    TupleList tl;
    tl.initialize( 3, 0, 0, 3 + L, (unsigned)std::max< size_t >( 1, nTuples ) );  // to_proc, srcGID, tgtGID | key(3), payload(L)
    tl.enableWriteAccess();
    for( size_t i = 0; i < nPieces; ++i )
    {
        if( m_meshOverlap->vecTargetFaceIx[i] < 0 ) continue;
        const int iu = cov_iu( srcGID[i] );
        if( iu < 0 || !covDir.is_shared( iu ) ) continue;
        const std::array< double, 3 > key = piece_geom_key( *m_meshOverlap, i );
        const int* sh                     = covDir.sharers( iu );
        for( int k = 0; k < covDir.num_sharers( iu ); ++k )
        {
            if( sh[k] == rank ) continue;
            if( tl.get_n() >= tl.get_max() )
                MB_SET_ERR( MB_FAILURE, "ghost piece exchange: tuple count exceeds the counted " << nTuples );
            const unsigned n     = tl.get_n();
            tl.vi_wr[3 * n]      = sh[k];
            tl.vi_wr[3 * n + 1]  = srcGID[i];
            tl.vi_wr[3 * n + 2]  = tgtGID[i];
            double* r            = &tl.vr_wr[( 3 + L ) * n];
            r[0]                 = key[0];
            r[1]                 = key[1];
            r[2]                 = key[2];
            for( int l = 0; l < L; ++l ) r[3 + l] = payload[i * L + l];
            tl.inc_n();
        }
    }
    ( m_pcomm->proc_config().crystal_router() )->gs_transfer( 1, tl, 0 );

    // Match what arrived to the local ghost pieces.
    typedef std::tuple< int, int, double, double, double > PieceKey;
    std::map< PieceKey, size_t > ghostOf;
    for( size_t g : ghost )
    {
        const std::array< double, 3 > key = piece_geom_key( *m_meshOverlap, g );
        ghostOf[PieceKey( srcGID[g], tgtGID[g], key[0], key[1], key[2] )] = g;
    }
    std::vector< char > filled( nPieces, 0 );
    for( unsigned i = 0; i < tl.get_n(); ++i )
    {
        const double* r = &tl.vr_rd[( 3 + L ) * i];
        auto it = ghostOf.find( PieceKey( tl.vi_rd[3 * i + 1], tl.vi_rd[3 * i + 2], r[0], r[1], r[2] ) );
        // A holder of the source cell with no ghost piece for it (the cell is in its coverage
        // box but meets none of its targets, or the piece is not the ghost of anything here)
        // has nothing to fill; drop the tuple.
        if( it == ghostOf.end() ) continue;
        for( int l = 0; l < L; ++l ) payload[it->second * L + l] = r[3 + l];
        filled[it->second] = 1;
    }
    for( size_t g : ghost )
        if( !filled[g] )
            MB_SET_ERR( MB_FAILURE, "ghost overlap piece (source " << srcGID[g] << ", target " << tgtGID[g]
                                                                   << ") received no integrals from its target's "
                                                                      "owner; the per-source-cell correction "
                                                                      "would be incomplete" );
    return MB_SUCCESS;
#endif
}

moab::ErrorCode moab::TempestOnlineMap::EmitAssembledGllRows( GllRowAssembler& asmb,
                                                              const std::vector< unsigned >& rowGdofOfLocal )
{
    // Directory over this rank's row DoFs (0-based global ids), as the row map lists them.
    std::vector< int > rowGdofs;
    rowGdofs.reserve( rowGdofOfLocal.size() );
    for( unsigned g : rowGdofOfLocal )
        if( g != UINT_MAX ) rowGdofs.push_back( (int)g );
    SharedDofDirectory dir;
    std::map< int, std::vector< std::pair< int, double > > > rows;
#ifdef MOAB_HAVE_MPI
    MB_CHK_ERR( dir.build( rowGdofs, m_pcomm ) );
    // Every sharer of a row DoF receives the same assembled row: each applies its own copy and
    // no value has to be reduced or forwarded at apply time. The owner mask below only decides
    // who writes the row to a file.
    MB_CHK_ERR( asmb.assemble_rows( dir, m_pcomm, rows, GllRowAssembler::Delivery::AllSharers ) );
#else
    MB_CHK_ERR( dir.build( rowGdofs ) );
    MB_CHK_ERR( asmb.assemble_rows( dir, rows ) );
#endif
    const std::vector< int >& uniq = dir.unique_gdofs();

    // gdof -> local row index; gdof -> local column index (extended for columns first seen here)
    std::map< int, int > localRowOf, localColOf;
    for( size_t i = 0; i < rowGdofOfLocal.size(); ++i )
        if( rowGdofOfLocal[i] != UINT_MAX ) localRowOf[(int)rowGdofOfLocal[i]] = (int)i;
    m_nColsAppended = 0;
    m_appColOfGid.clear();
    for( size_t j = 0; j < col_gdofmap.size() && (int)j < m_nTotDofs_SrcCov; ++j )
        if( col_gdofmap[j] != UINT_MAX ) localColOf.emplace( (int)col_gdofmap[j], (int)j );

    m_rowOwned.assign( rowGdofOfLocal.size(), 0 );
    SparseMatrix< double >& smatMap = this->GetSparseMatrix();
    for( const auto& kv : rows )
    {
        const int gdof = kv.first;
        auto iu        = std::lower_bound( uniq.begin(), uniq.end(), gdof );
        if( iu == uniq.end() || *iu != gdof ) MB_SET_ERR( MB_FAILURE, "assembled row " << gdof << " is not a local DoF" );
        auto lr = localRowOf.find( gdof );
        if( lr == localRowOf.end() ) MB_SET_ERR( MB_FAILURE, "assembled row " << gdof << " has no local index" );
        if( dir.is_owned( iu - uniq.begin() ) ) m_rowOwned[lr->second] = 1;
        for( const auto& cv : kv.second )
        {
            auto lc = localColOf.find( cv.first );
            if( lc == localColOf.end() )
            {
                // A source DoF this rank never had in coverage: it reached us inside a
                // neighbour's element row. It becomes the next column after the coverage
                // columns, so the matrix width m_nTotDofs_SrcCov + m_nColsAppended covers it
                // (col_gdofmap of a continuous source has an unused tail past the unique DoFs;
                // reuse it before growing).
                const int newCol = m_nTotDofs_SrcCov + m_nColsAppended++;
                if( (size_t)newCol >= col_gdofmap.size() ) col_gdofmap.resize( newCol + 1, UINT_MAX );
                col_gdofmap[newCol] = (unsigned)cv.first;
                lc                  = localColOf.emplace( cv.first, newCol ).first;
                m_appColOfGid[cv.first] = newCol;
            }
            smatMap( lr->second, lc->second ) = cv.second;  // terms were divided by J(n) per piece
        }
    }
    MB_CHK_ERR( this->ExtendCoverageForAssembledRows() );
    return MB_SUCCESS;
}

moab::ErrorCode moab::TempestOnlineMap::ExtendCoverageForAssembledRows()
{
#ifdef MOAB_HAVE_MPI
    if( !m_pcomm || m_pcomm->size() <= 1 ) return MB_SUCCESS;
    const int rank = m_pcomm->rank(), P = m_pcomm->size();
    const bool fvSource   = ( m_eInputType == DiscretizationType_FV );
    const int srcTagSize  = ( fvSource ? 1 : m_nDofsPEl_Src * m_nDofsPEl_Src );
    const std::vector< EntityHandle >& covOrdered = m_remapper->GetMeshEntitiesOrdered( Remapper::CoveringMesh );
    const size_t nCovOrig                         = covOrdered.size();

    // Collective even when this rank needs nothing: someone may need one of its cells.
    int anyAppended = m_nColsAppended, anyAppendedAll = 0;
    MPI_Allreduce( &anyAppended, &anyAppendedAll, 1, MPI_INT, MPI_SUM, m_pcomm->comm() );
    if( !anyAppendedAll ) return MB_SUCCESS;
    if( !rank )
        std::cout << "[ExtendCoverageForAssembledRows] " << anyAppendedAll
                  << " assembled-row columns name source cells outside their rank's coverage; extending the "
                     "coverage (generation " << m_remapper->GetCoverageGeneration() + 1 << ")\n";

    Tag gidTag = m_interface->globalId_tag();
    Tag origProcTag = 0, imaskTag = 0;
    if( m_interface->tag_get_handle( "orig_sending_processor", origProcTag ) != MB_SUCCESS ) origProcTag = 0;
    if( m_interface->tag_get_handle( "GRID_IMASK", imaskTag ) != MB_SUCCESS ) imaskTag = 0;

    // The coverage cells' DoF ids and the cell GLOBAL_IDs; the largest cell in the coverage
    // fixes the tuple width the cells travel in.
    std::vector< int > covDofs( nCovOrig * srcTagSize, -1 ), covGids( nCovOrig, -1 );
    if( nCovOrig )
    {
        MB_CHK_ERR( m_interface->tag_get_data( m_dofTagSrc, covOrdered.data(), nCovOrig, covDofs.data() ) );
        MB_CHK_ERR( m_interface->tag_get_data( gidTag, covOrdered.data(), nCovOrig, covGids.data() ) );
    }
    int maxVerts = 0;
    for( size_t j = 0; j < nCovOrig; ++j )
    {
        const EntityHandle* conn;
        int nconn;
        MB_CHK_ERR( m_interface->get_connectivity( covOrdered[j], conn, nconn ) );
        maxVerts = std::max( maxVerts, nconn );
    }
    MPI_Allreduce( MPI_IN_PLACE, &maxVerts, 1, MPI_INT, MPI_MAX, m_pcomm->comm() );

    // Step 1 -- rendezvous at rank (gid % P): offers name, for every DoF of every coverage cell,
    // the cell that carries it; requests name the DoFs behind the appended columns. The
    // rendezvous picks one provider per DoF -- a cell the coupler can feed (orig_sending_processor
    // >= 0) before one it cannot, then the lowest rank, then the lowest cell GLOBAL_ID -- so the
    // choice is the same for any arrival order.
    TupleList tlA;
    tlA.initialize( 6, 0, 0, 0, (unsigned)std::max< size_t >( 1, nCovOrig * srcTagSize + m_appColOfGid.size() ) );
    tlA.enableWriteAccess();
    auto pushA = [&]( int gid, int kind, int cellGid, int feedable ) {
        const unsigned n     = tlA.get_n();
        tlA.vi_wr[6 * n]     = gid % P;
        tlA.vi_wr[6 * n + 1] = gid;
        tlA.vi_wr[6 * n + 2] = kind;  // 0 offer, 1 request
        tlA.vi_wr[6 * n + 3] = rank;
        tlA.vi_wr[6 * n + 4] = cellGid;
        tlA.vi_wr[6 * n + 5] = feedable;
        tlA.inc_n();
    };
    for( size_t j = 0; j < nCovOrig; ++j )
    {
        int origProc = 0;
        if( origProcTag ) MB_CHK_ERR( m_interface->tag_get_data( origProcTag, &covOrdered[j], 1, &origProc ) );
        const int feedable = ( origProc >= 0 ? 0 : 1 );
        for( int s = 0; s < srcTagSize; ++s )
            if( covDofs[j * srcTagSize + s] > 0 ) pushA( covDofs[j * srcTagSize + s] - 1, 0, covGids[j], feedable );
    }
    for( const auto& kv : m_appColOfGid ) pushA( kv.first, 1, -1, 0 );
    ( m_pcomm->proc_config().crystal_router() )->gs_transfer( 1, tlA, 0 );

    std::map< int, std::tuple< int, int, int > > provider;  // gid -> (feedable, rank, cell gid)
    std::vector< std::pair< int, int > > requests;          // (gid, requester)
    for( unsigned i = 0; i < tlA.get_n(); ++i )
    {
        const int gid = tlA.vi_rd[6 * i + 1], kind = tlA.vi_rd[6 * i + 2], who = tlA.vi_rd[6 * i + 3];
        if( kind == 0 )
        {
            std::tuple< int, int, int > cand( tlA.vi_rd[6 * i + 5], who, tlA.vi_rd[6 * i + 4] );
            auto it = provider.find( gid );
            if( it == provider.end() || cand < it->second ) provider[gid] = cand;
        }
        else
            requests.emplace_back( gid, who );
    }
    int missing = 0, unfed = 0;  // unfed: requests served by a cell the coverage graph cannot feed
    TupleList tlB;  // to provider: (cell gid, requester)
    tlB.initialize( 3, 0, 0, 0, (unsigned)std::max< size_t >( 1, requests.size() ) );
    tlB.enableWriteAccess();
    for( const auto& rq : requests )
    {
        auto it = provider.find( rq.first );
        if( it == provider.end() )
        {
            missing++;
            continue;
        }
        if( std::get< 0 >( it->second ) ) unfed++;
        const unsigned n     = tlB.get_n();
        tlB.vi_wr[3 * n]     = std::get< 1 >( it->second );
        tlB.vi_wr[3 * n + 1] = std::get< 2 >( it->second );
        tlB.vi_wr[3 * n + 2] = rq.second;
        tlB.inc_n();
    }
    // Which copies the coupler can feed is a property of the coverage as a whole: a migrated
    // source carries orig_sending_processor >= 0 on every cell, a source loaded on these ranks
    // carries -1 on every cell (and only an id-based graph, iMOAB_ComputeCommGraph, feeds it --
    // the appended cells included). Only a mix -- some cells fed by iMOAB_CoverageGraph, an
    // appended one that it would skip -- leaves a column at zero, and iMOAB does not produce
    // such a coverage today; it is reported here in case a future workflow does.
    int counts[3] = { missing, unfed, 0 }, all[3] = { 0, 0, 0 };
    for( size_t j = 0; j < nCovOrig && !counts[2]; ++j )
    {
        int origProc = -1;
        if( origProcTag ) MB_CHK_ERR( m_interface->tag_get_data( origProcTag, &covOrdered[j], 1, &origProc ) );
        if( origProc >= 0 ) counts[2] = 1;
    }
    MPI_Allreduce( counts, all, 3, MPI_INT, MPI_SUM, m_pcomm->comm() );
    if( all[0] ) MB_SET_ERR( MB_FAILURE, all[0] << " appended source columns are in no rank's coverage" );
    if( all[1] && all[2] && is_root )
        std::cout << "[ExtendCoverageForAssembledRows] WARNING: " << all[1]
                  << " appended source cells exist only as copies iMOAB_CoverageGraph does not feed "
                     "(orig_sending_processor < 0) while other coverage cells are fed; their columns stay at "
                     "zero unless the coverage is fed by an id-based graph (iMOAB_ComputeCommGraph)\n";
    ( m_pcomm->proc_config().crystal_router() )->gs_transfer( 1, tlB, 0 );

    // Step 2 -- the provider ships each requested cell once per requester: GLOBAL_ID, the DoF
    // ids, the coupler's sender rank, the mask, and the vertices (GLOBAL_ID + coordinates) in
    // connectivity order, so the receiver rebuilds the cell with the same node order and the
    // same geometry.
    std::set< std::pair< int, int > > shipments;  // (requester, cell gid)
    for( unsigned i = 0; i < tlB.get_n(); ++i )
        shipments.emplace( tlB.vi_rd[3 * i + 2], tlB.vi_rd[3 * i + 1] );
    std::map< int, size_t > covIndexOfGid;
    for( size_t j = 0; j < nCovOrig; ++j ) covIndexOfGid.emplace( covGids[j], j );
    const int nIntsPerCell = 5 + srcTagSize + maxVerts;  // dest, cell gid, nverts, origProc, imask, dofs, vertex gids
    const int nRealsPerCell = 3 * maxVerts + srcTagSize;  // vertex coordinates, then the source area of each slot
    const DataArray1D< double >& srcAreas = this->GetSourceAreas();
    TupleList tlC;
    tlC.initialize( nIntsPerCell, 0, 0, nRealsPerCell, (unsigned)std::max< size_t >( 1, shipments.size() ) );
    tlC.enableWriteAccess();
    for( const auto& sh : shipments )
    {
        auto cit = covIndexOfGid.find( sh.second );
        if( cit == covIndexOfGid.end() )
            MB_SET_ERR( MB_FAILURE, "named provider of source cell " << sh.second << " does not hold it" );
        const EntityHandle cell = covOrdered[cit->second];
        const EntityHandle* conn;
        int nconn;
        MB_CHK_ERR( m_interface->get_connectivity( cell, conn, nconn ) );
        std::vector< int > vgids( nconn );
        std::vector< double > vcoords( 3 * nconn );
        MB_CHK_ERR( m_interface->tag_get_data( gidTag, conn, nconn, vgids.data() ) );
        MB_CHK_ERR( m_interface->get_coords( conn, nconn, vcoords.data() ) );
        int origProc = -1, imask = 1;
        if( origProcTag ) MB_CHK_ERR( m_interface->tag_get_data( origProcTag, &cell, 1, &origProc ) );
        if( imaskTag ) m_interface->tag_get_data( imaskTag, &cell, 1, &imask );
        const unsigned n = tlC.get_n();
        int* vi          = tlC.vi_wr + nIntsPerCell * n;
        vi[0]            = sh.first;
        vi[1]            = sh.second;
        vi[2]            = nconn;
        vi[3]            = origProc;
        vi[4]            = imask;
        for( int s = 0; s < srcTagSize; ++s ) vi[5 + s] = covDofs[cit->second * srcTagSize + s];
        double* vr = tlC.vr_wr + nRealsPerCell * n;
        for( int v = 0; v < maxVerts; ++v )
        {
            vi[5 + srcTagSize + v] = ( v < nconn ? vgids[v] : -1 );
            for( int d = 0; d < 3; ++d ) vr[3 * v + d] = ( v < nconn ? vcoords[3 * v + d] : 0.0 );
        }
        // The source area behind each slot's DoF (the FV cell area, or the assembled nodal area
        // of a continuous source), so the receiver's OfflineMap area array can cover the
        // appended columns as OfflineMap::CheckMap requires.
        for( int s = 0; s < srcTagSize; ++s )
        {
            const size_t slot = cit->second * srcTagSize + s;
            const int c       = ( slot < col_dtoc_dofmap.size() ? col_dtoc_dofmap[slot] : -1 );
            vr[3 * maxVerts + s] = ( c >= 0 && (unsigned)c < srcAreas.GetRows() ? srcAreas[c] : 0.0 );
        }
        tlC.inc_n();
    }
    ( m_pcomm->proc_config().crystal_router() )->gs_transfer( 1, tlC, 0 );

    // Step 3 -- rebuild the received cells. Vertices are matched by GLOBAL_ID against the
    // coverage vertices already here (the migration that built the coverage identifies them the
    // same way); a cell that two providers both sent is created once. The new cells enter the
    // ordered coverage list in ascending GLOBAL_ID, behind the original coverage.
    std::map< int, EntityHandle > vertexOfGid;
    {
        const Range& covVerts = m_remapper->m_covering_source_vertices;
        std::vector< int > vg( covVerts.size() );
        if( !covVerts.empty() ) MB_CHK_ERR( m_interface->tag_get_data( gidTag, covVerts, vg.data() ) );
        size_t k = 0;
        for( Range::const_iterator it = covVerts.begin(); it != covVerts.end(); ++it, ++k )
        {
            if( vg[k] <= 0 )
                MB_SET_ERR( MB_FAILURE, "coverage vertices lack a valid GLOBAL_ID; the appended source cells "
                                        "cannot be matched to them" );
            vertexOfGid.emplace( vg[k], *it );
        }
    }
    std::map< int, unsigned > tupleOfCellGid;
    for( unsigned i = 0; i < tlC.get_n(); ++i ) tupleOfCellGid.emplace( tlC.vi_rd[nIntsPerCell * i + 1], i );
    std::vector< EntityHandle > newCells;
    Range newVerts;
    std::vector< int > newDofs;
    std::vector< double > newAreas;
    for( const auto& kv : tupleOfCellGid )
    {
        const int* vi     = tlC.vi_rd + nIntsPerCell * kv.second;
        const double* vr  = tlC.vr_rd + nRealsPerCell * kv.second;
        const int cellGid = vi[1], nconn = vi[2];
        if( covIndexOfGid.count( cellGid ) )
            MB_SET_ERR( MB_FAILURE, "source cell " << cellGid << " arrived although it is already in the coverage" );
        std::vector< EntityHandle > conn( nconn );
        for( int v = 0; v < nconn; ++v )
        {
            const int vgid = vi[5 + srcTagSize + v];
            auto vit       = vertexOfGid.find( vgid );
            if( vit == vertexOfGid.end() )
            {
                EntityHandle vh;
                MB_CHK_ERR( m_interface->create_vertex( vr + 3 * v, vh ) );
                MB_CHK_ERR( m_interface->tag_set_data( gidTag, &vh, 1, &vgid ) );
                vit = vertexOfGid.emplace( vgid, vh ).first;
                newVerts.insert( vh );
            }
            conn[v] = vit->second;
        }
        EntityType etype = ( nconn == 3 ? MBTRI : ( nconn == 4 ? MBQUAD : MBPOLYGON ) );
        EntityHandle cell;
        MB_CHK_ERR( m_interface->create_element( etype, conn.data(), nconn, cell ) );
        MB_CHK_ERR( m_interface->tag_set_data( gidTag, &cell, 1, &cellGid ) );
        MB_CHK_ERR( m_interface->tag_set_data( m_dofTagSrc, &cell, 1, vi + 5 ) );
        if( origProcTag ) MB_CHK_ERR( m_interface->tag_set_data( origProcTag, &cell, 1, vi + 3 ) );
        if( imaskTag ) MB_CHK_ERR( m_interface->tag_set_data( imaskTag, &cell, 1, vi + 4 ) );
        newCells.push_back( cell );
        newDofs.insert( newDofs.end(), vi + 5, vi + 5 + srcTagSize );
        newAreas.insert( newAreas.end(), vr + 3 * maxVerts, vr + 3 * maxVerts + srcTagSize );
    }
    MB_CHK_ERR( m_remapper->AppendCoverageEntities( newCells, newVerts ) );
    // Every rank is here (the early return above is collective), so the generation is uniform.
    m_remapper->MarkCoverageChanged();

    // Step 4 -- the new cells' tag slots feed the appended columns (or a coverage column of a
    // continuous source when the cell shares that node with the coverage); slots carrying a DoF
    // no row references are ignored, as an FV slot outside the coverage would be.
    std::map< int, int > colOfGid( m_appColOfGid );
    for( size_t j = 0; j < nCovOrig * srcTagSize && j < col_gdofmap.size() && (int)j < m_nTotDofs_SrcCov; ++j )
        if( col_gdofmap[j] != UINT_MAX ) colOfGid.emplace( (int)col_gdofmap[j], (int)j );
    col_dtoc_dofmap.resize( ( nCovOrig + newCells.size() ) * srcTagSize, -1 );
    // OfflineMap::CheckMap asserts that the source area array spans every matrix column; the
    // appended columns get the area their provider holds for the same DoF (the writer never
    // reads past m_nTotDofs_SrcCov, so area_a in the file is unchanged).
    DataArray1D< double >& areas = this->GetSourceAreas();
    if( areas.GetRows() < (size_t)( m_nTotDofs_SrcCov + m_nColsAppended ) )
    {
        DataArray1D< double > grown( m_nTotDofs_SrcCov + m_nColsAppended );
        for( size_t c = 0; c < areas.GetRows(); ++c ) grown[c] = areas[c];
        areas = grown;
    }
    std::vector< char > fed( m_nColsAppended, 0 );
    for( size_t j = 0; j < newCells.size(); ++j )
        for( int s = 0; s < srcTagSize; ++s )
        {
            const int gdof = newDofs[j * srcTagSize + s] - 1;
            auto it        = colOfGid.find( gdof );
            if( it == colOfGid.end() ) continue;
            col_dtoc_dofmap[( nCovOrig + j ) * srcTagSize + s] = it->second;
            if( it->second >= m_nTotDofs_SrcCov )
            {
                fed[it->second - m_nTotDofs_SrcCov] = 1;
                areas[it->second]                   = newAreas[j * srcTagSize + s];
            }
        }
    for( int c = 0; c < m_nColsAppended; ++c )
        if( !fed[c] )
            MB_SET_ERR( MB_FAILURE, "appended source column " << col_gdofmap[m_nTotDofs_SrcCov + c]
                                                                 << " is carried by none of the received cells" );
#endif
    return MB_SUCCESS;
}

moab::ErrorCode moab::TempestOnlineMap::AssembleCoverageNodalAreas( const DataArray3D< int >& dataGLLNodesCov,
                                                                    const DataArray3D< double >& dataGLLJacobianCov,
                                                                    const DataArray3D< int >& dataGLLNodesOwned,
                                                                    const DataArray3D< double >& dataGLLJacobianOwned,
                                                                    DataArray1D< double >& covNodalArea )
{
    // The coverage set of a rank need not contain every element meeting at one of its nodes;
    // the owned set of *some* rank does, for every element. Feeding both -- the coverage copy
    // and the owned copy of an element carry the same GLOBAL_ID and bitwise the same J_e, and
    // the assembler counts a replicated element once -- makes the sum complete on every holder.
    const int nP     = dataGLLNodesCov.GetRows();
    const int nCov   = dataGLLNodesCov.GetSubColumns();
    const int nOwned = dataGLLNodesOwned.GetSubColumns();

    auto gids_of = [&]( Remapper::IntersectionContext ctx, int n, std::vector< int >& out ) -> ErrorCode {
        const std::vector< EntityHandle >& ents = m_remapper->GetMeshEntitiesOrdered( ctx );
        if( (int)ents.size() != n )
            MB_SET_ERR( MB_FAILURE, "context has " << n << " faces but " << ents.size() << " ordered entities" );
        out.assign( n, -1 );
        if( n ) MB_CHK_ERR( m_interface->tag_get_data( m_interface->globalId_tag(), ents.data(), n, out.data() ) );
        return MB_SUCCESS;
    };
    std::vector< int > covGid, ownGid;
    MB_CHK_ERR( gids_of( Remapper::CoveringMesh, nCov, covGid ) );
    MB_CHK_ERR( gids_of( Remapper::SourceMesh, nOwned, ownGid ) );

    // local unique coverage DoF -> global DoF (col_gdofmap), and the owned side (srccol_gdofmap)
    int nCovDofs = 0;
    for( int p = 0; p < nP; p++ )
        for( int q = 0; q < nP; q++ )
            for( int j = 0; j < nCov; j++ ) nCovDofs = std::max( nCovDofs, dataGLLNodesCov[p][q][j] );
    std::vector< int > gdofs;
    gdofs.reserve( nCovDofs );
    for( int l = 0; l < nCovDofs; l++ )
    {
        if( (size_t)l >= col_gdofmap.size() || col_gdofmap[l] == UINT_MAX )
            MB_SET_ERR( MB_FAILURE, "coverage GLL DoF " << l << " has no global id" );
        gdofs.push_back( (int)col_gdofmap[l] );
    }
    GllRowAssembler asmb;
    for( int j = 0; j < nCov; j++ )
        for( int p = 0; p < nP; p++ )
            for( int q = 0; q < nP; q++ )
                asmb.add_nodal( gdofs[dataGLLNodesCov[p][q][j] - 1], covGid[j], dataGLLJacobianCov[p][q][j], p * nP + q );
    for( int j = 0; j < nOwned; j++ )
        for( int p = 0; p < nP; p++ )
            for( int q = 0; q < nP; q++ )
            {
                const int l = dataGLLNodesOwned[p][q][j] - 1;
                if( (size_t)l >= srccol_gdofmap.size() || srccol_gdofmap[l] == UINT_MAX )
                    MB_SET_ERR( MB_FAILURE, "owned GLL DoF " << l << " has no global id" );
                asmb.add_nodal( (int)srccol_gdofmap[l], ownGid[j], dataGLLJacobianOwned[p][q][j], p * nP + q );
            }
    // the directory must know every id a term refers to
    std::vector< int > allGdofs( gdofs );
    for( unsigned g : srccol_gdofmap )
        if( g != UINT_MAX ) allGdofs.push_back( (int)g );

    SharedDofDirectory dir;
    std::vector< double > assembled;
#ifdef MOAB_HAVE_MPI
    MB_CHK_ERR( dir.build( allGdofs, m_pcomm ) );
    MB_CHK_ERR( asmb.assemble_nodal( dir, m_pcomm, assembled ) );
#else
    MB_CHK_ERR( dir.build( allGdofs ) );
    MB_CHK_ERR( asmb.assemble_nodal( dir, assembled ) );
#endif
    const std::vector< int >& uniq = dir.unique_gdofs();
    covNodalArea.Allocate( nCovDofs );
    for( int l = 0; l < nCovDofs; l++ )
    {
        auto it = std::lower_bound( uniq.begin(), uniq.end(), gdofs[l] );
        if( it == uniq.end() || *it != gdofs[l] ) MB_SET_ERR( MB_FAILURE, "coverage DoF missing from directory" );
        covNodalArea[l] = assembled[it - uniq.begin()];
    }
    return MB_SUCCESS;
}

#include "FiniteElementTools.h"
#include "CoordTransforms.h"

void moab::TempestOnlineMap::InitializeCoordinatesFromMeshFE( const Mesh& mesh,
                                                              int nP,
                                                              const DataArray3D< int >& dataGLLnodes,
                                                              DataArray1D< double >& dCenterLon,
                                                              DataArray1D< double >& dCenterLat,
                                                              DataArray2D< double >& dVertexLon,
                                                              DataArray2D< double >& dVertexLat )
{
    OfflineMap::InitializeCoordinatesFromMeshFE( mesh, nP, dataGLLnodes, dCenterLon, dCenterLat, dVertexLon,
                                                 dVertexLat );

    // Which side are we? The writer calls this with the owned source or the owned target mesh.
    // Everything below is collective, so every early exit must be taken by all ranks together.
    const bool isSrc = ( &mesh == m_meshInput );
    const std::vector< unsigned >& gmap = isSrc ? srccol_gdofmap : row_gdofmap;
    const std::vector< EntityHandle >& ents =
        m_remapper->GetMeshEntitiesOrdered( isSrc ? Remapper::SourceMesh : Remapper::TargetMesh );
    int usable = ( ( isSrc || &mesh == m_meshOutput ) && ents.size() == mesh.faces.size() ) ? 1 : 0;
    for( size_t k = 0; usable && k < dataGLLnodes.GetSubColumns(); k++ )
        for( size_t i = 0; usable && i < dataGLLnodes.GetRows(); i++ )
            for( size_t j = 0; usable && j < dataGLLnodes.GetColumns(); j++ )
            {
                const int iNode = dataGLLnodes[i][j][k] - 1;
                if( iNode < 0 || (size_t)iNode >= gmap.size() || gmap[iNode] == UINT_MAX ) usable = 0;
            }
#ifdef MOAB_HAVE_MPI
    if( m_pcomm && m_pcomm->size() > 1 )
    {
        int u = usable;
        MPI_Allreduce( &u, &usable, 1, MPI_INT, MPI_MIN, m_pcomm->comm() );
    }
#endif
    if( !usable ) return;  // keep the base-class coordinates, on every rank
    std::vector< int > gid( ents.size(), -1 );
    if( !ents.empty() &&
        MB_SUCCESS != m_interface->tag_get_data( m_interface->globalId_tag(), ents.data(), ents.size(), gid.data() ) )
        _EXCEPTIONT( "cannot read element GLOBAL_IDs for GLL node coordinates" );

    DataArray1D< double > dG;
    GetDefaultNodalLocations( nP, dG );
    GllRowAssembler aLon, aLat;
    std::vector< int > gdofs;
    for( size_t k = 0; k < dataGLLnodes.GetSubColumns(); k++ )
    {
        const Face& face = mesh.faces[k];
        for( size_t i = 0; i < dataGLLnodes.GetRows(); i++ )
            for( size_t j = 0; j < dataGLLnodes.GetColumns(); j++ )
            {
                const int iNode = dataGLLnodes[i][j][k] - 1;
                Node node;
                ApplyLocalMap( face, mesh.nodes, dG[j], dG[i], node );
                double lon, lat;
                XYZtoRLL_Deg( node.x, node.y, node.z, lon, lat );
                aLon.add_nodal( (int)gmap[iNode], gid[k], lon, i * nP + j );
                aLat.add_nodal( (int)gmap[iNode], gid[k], lat, i * nP + j );
                gdofs.push_back( (int)gmap[iNode] );
            }
    }
    SharedDofDirectory dir;
    std::vector< double > outLon, outLat;
#ifdef MOAB_HAVE_MPI
    if( MB_SUCCESS != dir.build( gdofs, m_pcomm ) ||
        MB_SUCCESS != aLon.assemble_nodal( dir, m_pcomm, outLon, GllRowAssembler::Reduction::LastByElement ) ||
        MB_SUCCESS != aLat.assemble_nodal( dir, m_pcomm, outLat, GllRowAssembler::Reduction::LastByElement ) )
        _EXCEPTIONT( "canonical GLL node coordinates: assembly failed" );
#else
    if( MB_SUCCESS != dir.build( gdofs ) ||
        MB_SUCCESS != aLon.assemble_nodal( dir, outLon, GllRowAssembler::Reduction::LastByElement ) ||
        MB_SUCCESS != aLat.assemble_nodal( dir, outLat, GllRowAssembler::Reduction::LastByElement ) )
        _EXCEPTIONT( "canonical GLL node coordinates: assembly failed" );
#endif
    const std::vector< int >& uniq = dir.unique_gdofs();
    for( unsigned iNode = 0; iNode < dCenterLon.GetRows(); iNode++ )
    {
        if( iNode >= gmap.size() || gmap[iNode] == UINT_MAX ) continue;
        auto it = std::lower_bound( uniq.begin(), uniq.end(), (int)gmap[iNode] );
        if( it == uniq.end() || *it != (int)gmap[iNode] ) continue;
        dCenterLon[iNode] = outLon[it - uniq.begin()];
        dCenterLat[iNode] = outLat[it - uniq.begin()];
    }
}

moab::ErrorCode moab::TempestOnlineMap::CheckGllDofCounts( DiscretizationType srcType, DiscretizationType tgtType )
{
    struct Side
    {
        const char* name;
        DiscretizationType type;
        int nP;
        const std::vector< unsigned >* gmap;
        Remapper::IntersectionContext ctx;
        const Mesh* mesh;
    };
    const Side sides[2] = { { "source", srcType, m_nDofsPEl_Src, &srccol_gdofmap, Remapper::SourceMesh, m_meshInput },
                            { "target", tgtType, m_nDofsPEl_Dest, &row_gdofmap, Remapper::TargetMesh, m_meshOutput } };
    for( const Side& sd : sides )
    {
        // the discretization type is the same on every rank, so this skip is collective-safe;
        // an empty DoF map on one rank is not, so it is not a reason to skip
        if( sd.type != DiscretizationType_CGLL && sd.type != DiscretizationType_DGLL ) continue;
        std::vector< int > ids;
        ids.reserve( sd.gmap->size() );
        for( unsigned g : *sd.gmap )
            if( g != UINT_MAX ) ids.push_back( (int)g );
        std::sort( ids.begin(), ids.end() );
        const size_t nLocalDistinct = std::unique( ids.begin(), ids.end() ) - ids.begin();
        ids.resize( nLocalDistinct );
        const long nOwnedElems = (long)m_remapper->GetMeshEntitiesOrdered( sd.ctx ).size();
        const long np2         = (long)sd.nP * sd.nP;
        // a discontinuous space has nP^2 distinct ids per element, on this rank alone
        if( sd.type == DiscretizationType_DGLL && (long)nLocalDistinct != nOwnedElems * np2 )
            MB_SET_ERR( MB_FAILURE, sd.name << " DGLL DoF ids: " << nLocalDistinct << " distinct for " << nOwnedElems
                                            << " elements, expected " << nOwnedElems * np2
                                            << " (is the DoF tag the per-element numbering?)" );
        int allQuads = 1;
        if( sd.mesh )
            for( size_t k = 0; k < sd.mesh->faces.size(); ++k )
                if( sd.mesh->faces[k].edges.size() != 4 ) allQuads = 0;
        long nElemsGlobal = nOwnedElems;
        long nDofsGlobal  = (long)nLocalDistinct;
        SharedDofDirectory dir;
#ifdef MOAB_HAVE_MPI
        if( m_pcomm && m_pcomm->size() > 1 )
        {
            long loc = nOwnedElems;
            MPI_Allreduce( &loc, &nElemsGlobal, 1, MPI_LONG, MPI_SUM, m_pcomm->comm() );
            int aq = allQuads;
            MPI_Allreduce( &aq, &allQuads, 1, MPI_INT, MPI_MIN, m_pcomm->comm() );
            MB_CHK_ERR( dir.build( ids, m_pcomm ) );
            nDofsGlobal = dir.global_num_dofs();
        }
#endif
        long expected = -1;
        const char* rule = "";
        if( sd.type == DiscretizationType_DGLL )
        {
            expected = nElemsGlobal * np2;
            rule     = "F*nP^2";
        }
        else if( allQuads )
        {
            expected = nElemsGlobal * ( sd.nP - 1 ) * ( sd.nP - 1 ) + 2;
            rule     = "F*(nP-1)^2 + 2 for a closed all-quadrilateral mesh";
        }
        if( expected >= 0 && nDofsGlobal != expected )
        {
            // The continuous closed form assumes a closed genus-0 surface. A regional or
            // limited-area spectral-element mesh has boundary nodes with fewer sharers, so its
            // count is legitimately different; only a closed mesh with the wrong count has a
            // bad DoF tag. (The mismatch is a global fact, so this query is reached uniformly.)
            bool open = false;
            if( sd.type == DiscretizationType_CGLL ) MB_CHK_ERR( m_remapper->MeshHasBoundary( sd.ctx, open ) );
            if( open )
            {
                if( is_root )
                    std::cout << "  DoF count check (" << sd.name << "): " << nDofsGlobal
                              << " distinct global ids; the mesh has a boundary, so the closed form " << rule
                              << " (" << expected << ") does not apply\n";
                continue;
            }
            MB_SET_ERR( MB_FAILURE, sd.name << " " << ( sd.type == DiscretizationType_CGLL ? "CGLL" : "DGLL" )
                                            << " space has " << nDofsGlobal << " distinct global DoF ids for "
                                            << nElemsGlobal << " elements at nP=" << sd.nP << "; the closed form "
                                            << rule << " gives " << expected
                                            << " on a closed mesh. The DoF tag is not the numbering this "
                                               "discretization expects." );
        }
        if( is_root )
            std::cout << "  DoF count check (" << sd.name << "): " << nDofsGlobal << " distinct global ids"
                      << ( expected >= 0 ? " = " : " (no closed form for this mesh)" ) << ( expected >= 0 ? rule : "" )
                      << "\n";
    }
    return MB_SUCCESS;
}
