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
 *      continuous-GLL nodes via GllRowAssembler, in ascending element GLOBAL_ID order, and
 *      owner-only emission into the sparse matrix. Columns the owner has never seen (source DoFs
 *      in a neighbour's coverage) are appended to the column DoF map.
 */

#include "moab/Remapping/TempestOnlineMap.hpp"
#include "moab/Remapping/SharedDofDirectory.hpp"
#include "moab/Remapping/GllRowAssembler.hpp"
#include "moab/TupleList.hpp"
#ifdef MOAB_HAVE_MPI
#include "moab/gs.hpp"
#endif

#include <algorithm>
#include <array>
#include <map>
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
    asmb.flush_pieces();

    // Directory over this rank's row DoFs (0-based global ids), as the row map lists them.
    std::vector< int > rowGdofs;
    rowGdofs.reserve( rowGdofOfLocal.size() );
    for( unsigned g : rowGdofOfLocal )
        if( g != UINT_MAX ) rowGdofs.push_back( (int)g );
    SharedDofDirectory dir;
    std::vector< double > nodal;
    std::map< int, std::vector< std::pair< int, double > > > rows;
#ifdef MOAB_HAVE_MPI
    MB_CHK_ERR( dir.build( rowGdofs, m_pcomm ) );
    MB_CHK_ERR( asmb.assemble_nodal( dir, m_pcomm, nodal ) );
    MB_CHK_ERR( asmb.assemble_rows( dir, m_pcomm, rows ) );
#else
    MB_CHK_ERR( dir.build( rowGdofs ) );
    MB_CHK_ERR( asmb.assemble_nodal( dir, nodal ) );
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
        const double J = nodal[iu - uniq.begin()];
        auto lr        = localRowOf.find( gdof );
        if( lr == localRowOf.end() ) MB_SET_ERR( MB_FAILURE, "assembled row " << gdof << " has no local index" );
        m_rowOwned[lr->second] = 1;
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
            smatMap( lr->second, lc->second ) = cv.second / J;
        }
    }
    MB_CHK_ERR( this->SetupExchangeApply( dir, localRowOf ) );
    return MB_SUCCESS;
}

moab::ErrorCode moab::TempestOnlineMap::SetupExchangeApply( const SharedDofDirectory& dir,
                                                            const std::map< int, int >& localRowOf )
{
    m_appColSendTo.clear();
    m_appColSendCol.clear();
    m_appColSendGid.clear();
    m_rowSendTo.clear();
    m_rowSendRow.clear();
    m_rowSendGid.clear();
    m_rowOfGid.clear();
    m_applyExchange = true;
#ifdef MOAB_HAVE_MPI
    if( !m_pcomm || m_pcomm->size() <= 1 ) return MB_SUCCESS;
    const int rank = m_pcomm->rank(), P = m_pcomm->size();

    // Rows: the owner of a shared node sends its value to every other holder.
    const std::vector< int >& uniq = dir.unique_gdofs();
    for( size_t iu = 0; iu < uniq.size(); ++iu )
    {
        auto lr = localRowOf.find( uniq[iu] );
        if( lr == localRowOf.end() ) continue;
        if( dir.owner( (int)iu ) == rank )
        {
            const int* sh = dir.sharers( (int)iu );
            for( int k = 0; k < dir.num_sharers( (int)iu ); ++k )
                if( sh[k] != rank )
                {
                    m_rowSendTo.push_back( sh[k] );
                    m_rowSendRow.push_back( lr->second );
                    m_rowSendGid.push_back( uniq[iu] );
                }
        }
        else
            m_rowOfGid[uniq[iu]] = lr->second;
    }

    // Appended columns: rendezvous at rank gid % P. Every rank offers the gids of its coverage
    // columns and requests its appended ones; the rendezvous names the lowest offering rank as
    // provider and tells it who needs what.
    std::map< int, int > covColOfGid;
    for( int j = 0; j < m_nTotDofs_SrcCov && j < (int)col_gdofmap.size(); ++j )
        if( col_gdofmap[j] != UINT_MAX ) covColOfGid.emplace( (int)col_gdofmap[j], j );
    TupleList tlA;
    tlA.initialize( 4, 0, 0, 0, (unsigned)std::max< size_t >( 1, covColOfGid.size() + m_appColOfGid.size() ) );
    tlA.enableWriteAccess();
    auto pushA = [&]( int gid, int kind ) {
        const unsigned n   = tlA.get_n();
        tlA.vi_wr[4 * n]     = gid % P;
        tlA.vi_wr[4 * n + 1] = gid;
        tlA.vi_wr[4 * n + 2] = kind;  // 0 offer, 1 request
        tlA.vi_wr[4 * n + 3] = rank;
        tlA.inc_n();
    };
    for( const auto& kv : covColOfGid ) pushA( kv.first, 0 );
    for( const auto& kv : m_appColOfGid ) pushA( kv.first, 1 );
    ( m_pcomm->proc_config().crystal_router() )->gs_transfer( 1, tlA, 0 );

    std::map< int, int > provider;                          // gid -> lowest offering rank
    std::vector< std::pair< int, int > > requests;          // (gid, requester)
    for( unsigned i = 0; i < tlA.get_n(); ++i )
    {
        const int gid = tlA.vi_rd[4 * i + 1], kind = tlA.vi_rd[4 * i + 2], who = tlA.vi_rd[4 * i + 3];
        if( kind == 0 )
        {
            auto it = provider.find( gid );
            if( it == provider.end() || who < it->second ) provider[gid] = who;
        }
        else
            requests.emplace_back( gid, who );
    }
    int missing = 0;
    TupleList tlB;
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
        const unsigned n   = tlB.get_n();
        tlB.vi_wr[3 * n]     = it->second;
        tlB.vi_wr[3 * n + 1] = rq.first;
        tlB.vi_wr[3 * n + 2] = rq.second;
        tlB.inc_n();
    }
    int missingAll = 0;
    MPI_Allreduce( &missing, &missingAll, 1, MPI_INT, MPI_SUM, m_pcomm->comm() );
    if( missingAll )
        MB_SET_ERR( MB_FAILURE, missingAll << " appended source columns are in no rank's coverage" );
    ( m_pcomm->proc_config().crystal_router() )->gs_transfer( 1, tlB, 0 );
    for( unsigned i = 0; i < tlB.get_n(); ++i )
    {
        const int gid = tlB.vi_rd[3 * i + 1], who = tlB.vi_rd[3 * i + 2];
        auto c        = covColOfGid.find( gid );
        if( c == covColOfGid.end() ) MB_SET_ERR( MB_FAILURE, "named provider of column " << gid << " does not hold it" );
        m_appColSendTo.push_back( who );
        m_appColSendCol.push_back( c->second );
        m_appColSendGid.push_back( gid );
    }
#else
    (void)dir;
    (void)localRowOf;
#endif
    return MB_SUCCESS;
}

moab::ErrorCode moab::TempestOnlineMap::ExchangeAppendedColumns()
{
#ifdef MOAB_HAVE_MPI
    if( !m_applyExchange || !m_pcomm || m_pcomm->size() <= 1 ) return MB_SUCCESS;
    TupleList tl;
    tl.initialize( 2, 0, 0, 1, (unsigned)std::max< size_t >( 1, m_appColSendTo.size() ) );
    tl.enableWriteAccess();
    for( size_t k = 0; k < m_appColSendTo.size(); ++k )
    {
        const unsigned n = tl.get_n();
        tl.vi_wr[2 * n]     = m_appColSendTo[k];
        tl.vi_wr[2 * n + 1] = m_appColSendGid[k];
        tl.vr_wr[n]         = m_colVector( m_appColSendCol[k] );
        tl.inc_n();
    }
    ( m_pcomm->proc_config().crystal_router() )->gs_transfer( 1, tl, 0 );
    size_t got = 0;
    for( unsigned i = 0; i < tl.get_n(); ++i )
    {
        auto it = m_appColOfGid.find( tl.vi_rd[2 * i + 1] );
        if( it == m_appColOfGid.end() ) MB_SET_ERR( MB_FAILURE, "received an unrequested column value" );
        m_colVector( it->second ) = tl.vr_rd[i];
        got++;
    }
    if( got != m_appColOfGid.size() )
        MB_SET_ERR( MB_FAILURE, "received " << got << " of " << m_appColOfGid.size() << " appended column values" );
#endif
    return MB_SUCCESS;
}

moab::ErrorCode moab::TempestOnlineMap::ExchangeOwnedRows()
{
#ifdef MOAB_HAVE_MPI
    if( !m_applyExchange || !m_pcomm || m_pcomm->size() <= 1 ) return MB_SUCCESS;
    TupleList tl;
    tl.initialize( 2, 0, 0, 1, (unsigned)std::max< size_t >( 1, m_rowSendTo.size() ) );
    tl.enableWriteAccess();
    for( size_t k = 0; k < m_rowSendTo.size(); ++k )
    {
        const unsigned n = tl.get_n();
        tl.vi_wr[2 * n]     = m_rowSendTo[k];
        tl.vi_wr[2 * n + 1] = m_rowSendGid[k];
        tl.vr_wr[n]         = m_rowVector( m_rowSendRow[k] );
        tl.inc_n();
    }
    ( m_pcomm->proc_config().crystal_router() )->gs_transfer( 1, tl, 0 );
    size_t got = 0;
    for( unsigned i = 0; i < tl.get_n(); ++i )
    {
        auto it = m_rowOfGid.find( tl.vi_rd[2 * i + 1] );
        if( it == m_rowOfGid.end() ) MB_SET_ERR( MB_FAILURE, "received a row value for a node this rank does not hold" );
        m_rowVector( it->second ) = tl.vr_rd[i];
        got++;
    }
    if( got != m_rowOfGid.size() )
        MB_SET_ERR( MB_FAILURE, "received " << got << " of " << m_rowOfGid.size() << " non-owned row values" );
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
                asmb.add_nodal( gdofs[dataGLLNodesCov[p][q][j] - 1], covGid[j], dataGLLJacobianCov[p][q][j] );
    for( int j = 0; j < nOwned; j++ )
        for( int p = 0; p < nP; p++ )
            for( int q = 0; q < nP; q++ )
            {
                const int l = dataGLLNodesOwned[p][q][j] - 1;
                if( (size_t)l >= srccol_gdofmap.size() || srccol_gdofmap[l] == UINT_MAX )
                    MB_SET_ERR( MB_FAILURE, "owned GLL DoF " << l << " has no global id" );
                asmb.add_nodal( (int)srccol_gdofmap[l], ownGid[j], dataGLLJacobianOwned[p][q][j] );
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
    for( int k = 0; usable && k < dataGLLnodes.GetSubColumns(); k++ )
        for( int i = 0; usable && i < dataGLLnodes.GetRows(); i++ )
            for( int j = 0; usable && j < dataGLLnodes.GetColumns(); j++ )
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
    for( int k = 0; k < dataGLLnodes.GetSubColumns(); k++ )
    {
        const Face& face = mesh.faces[k];
        for( int i = 0; i < dataGLLnodes.GetRows(); i++ )
            for( int j = 0; j < dataGLLnodes.GetColumns(); j++ )
            {
                const int iNode = dataGLLnodes[i][j][k] - 1;
                Node node;
                ApplyLocalMap( face, mesh.nodes, dG[j], dG[i], node );
                double lon, lat;
                XYZtoRLL_Deg( node.x, node.y, node.z, lon, lat );
                aLon.add_nodal( (int)gmap[iNode], gid[k], lon );
                aLat.add_nodal( (int)gmap[iNode], gid[k], lat );
                gdofs.push_back( (int)gmap[iNode] );
            }
    }
    SharedDofDirectory dir;
    std::vector< double > outLon, outLat;
#ifdef MOAB_HAVE_MPI
    if( MB_SUCCESS != dir.build( gdofs, m_pcomm ) ||
        MB_SUCCESS != aLon.assemble_nodal( dir, m_pcomm, outLon, GllRowAssembler::Reduction::FirstByElement ) ||
        MB_SUCCESS != aLat.assemble_nodal( dir, m_pcomm, outLat, GllRowAssembler::Reduction::FirstByElement ) )
        _EXCEPTIONT( "canonical GLL node coordinates: assembly failed" );
#else
    if( MB_SUCCESS != dir.build( gdofs ) ||
        MB_SUCCESS != aLon.assemble_nodal( dir, outLon, GllRowAssembler::Reduction::FirstByElement ) ||
        MB_SUCCESS != aLat.assemble_nodal( dir, outLat, GllRowAssembler::Reduction::FirstByElement ) )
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
            MB_SET_ERR( MB_FAILURE, sd.name << " " << ( sd.type == DiscretizationType_CGLL ? "CGLL" : "DGLL" )
                                            << " space has " << nDofsGlobal << " distinct global DoF ids for "
                                            << nElemsGlobal << " elements at nP=" << sd.nP << "; the closed form "
                                            << rule << " gives " << expected
                                            << ". Either the DoF tag is not the numbering this discretization "
                                               "expects, or the mesh is not closed." );
        if( is_root )
            std::cout << "  DoF count check (" << sd.name << "): " << nDofsGlobal << " distinct global ids"
                      << ( expected >= 0 ? " = " : " (no closed form for this mesh)" ) << ( expected >= 0 ? rule : "" )
                      << "\n";
    }
    return MB_SUCCESS;
}
