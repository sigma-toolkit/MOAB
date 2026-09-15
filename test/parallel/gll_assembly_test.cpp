/*
 * gll_assembly_test: SharedDofDirectory + GllRowAssembler.
 *
 * Model problem: a 1-D chain of NELEM "elements", each carrying NP DoFs, with neighbouring
 * elements sharing their end DoF -- the connectivity of a CGLL edge, which is what makes rows
 * on a partition boundary incomplete. Element e (0-based) owns DoFs [e*(NP-1) .. e*(NP-1)+NP-1]
 * and has GLOBAL_ID e+1. Elements are dealt to ranks round-robin, deliberately NOT in
 * contiguous blocks, so a shared DoF generally has its two elements on different ranks and the
 * element GLOBAL_ID order differs from the rank order.
 *
 * Checks, for any number of ranks:
 *   - every DoF has exactly one owner, owners agree across sharers, interior DoFs are unshared;
 *   - the assembled nodal sum equals the serial sum of the same terms, bitwise, on every sharer;
 *   - the assembled rows of owned DoFs equal the serial assembly, bitwise, and together the
 *     ranks own each DoF exactly once;
 *   - adding the element terms in a different local order does not change any assembled value.
 *
 * Run with 1..N ranks: the parallel result must be bit-identical to the 1-rank result.
 */

#include "moab/Core.hpp"
#include "moab/earthsystem/remapping/SharedDofDirectory.hpp"
#include "moab/earthsystem/remapping/GllRowAssembler.hpp"
#include "TestUtil.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <vector>

#ifdef MOAB_HAVE_MPI
#include "moab_mpi.h"
#include "moab/ParallelComm.hpp"
#endif

using namespace moab;

const int NELEM = 12;
const int NP    = 4;
const int NCOL  = 5;  // columns per element row, to give the rows some width

static int ndofs_total()
{
    return NELEM * ( NP - 1 ) + 1;
}

// Deterministic, irrational-ish values so an accidental reordering shows up in the last bits.
static double nodal_value( int e, int s )
{
    return std::sqrt( 2.0 + e ) * ( 1.0 + 0.125 * s ) / 3.0;
}
static double row_value( int e, int s, int c )
{
    return std::sqrt( 3.0 + e ) * ( 1.0 + 0.0625 * s ) / ( 7.0 + c );
}
static int dof_of( int e, int s )
{
    return e * ( NP - 1 ) + s;
}
static int col_of( int e, int c )
{
    return ( e + c ) % ndofs_total();
}

/// Serial reference: assemble everything on one rank, in the canonical order, by hand.
///
/// @param[out] rowsSplit the same rows, but with every element's term delivered as two overlap
///        pieces of 0.25 and 0.75 of it: the canonical order is (column, source element, target
///        element, piece), so each element contributes 0.25 v then 0.75 v, elements ascending.
///        A shared DoF gets terms from the two elements meeting at it, so this is NOT
///        0.25 * total + 0.75 * total -- the re-association is per element, not per entry.
static void reference( std::vector< double >& nodal,
                       std::map< int, std::vector< std::pair< int, double > > >& rows,
                       std::map< int, std::vector< std::pair< int, double > > >& rowsSplit )
{
    nodal.assign( ndofs_total(), 0.0 );
    rows.clear();
    rowsSplit.clear();
    // canonical order is (dof, [col,] element GLOBAL_ID) and element GLOBAL_ID increases with e
    for( int e = 0; e < NELEM; ++e )
        for( int s = 0; s < NP; ++s )
            nodal[dof_of( e, s )] += nodal_value( e, s );

    std::map< int, std::map< int, double > > acc, accSplit;
    for( int e = 0; e < NELEM; ++e )
        for( int s = 0; s < NP; ++s )
            for( int c = 0; c < NCOL; ++c )
            {
                // The pieces are rounded to double BEFORE being accumulated. Written as
                // `sum += 0.25 * v` the compiler may contract the multiply and the add into one
                // fused multiply-add -- it does, now that MOAB_STRICT_FP_TRAPS is off by
                // default -- which rounds once where the assembler rounds twice: the assembler
                // is handed the pieces as values and only ever adds them.
                const double v  = row_value( e, s, c );
                const double lo = 0.25 * v;
                const double hi = 0.75 * v;
                acc[dof_of( e, s )][col_of( e, c )] += v;
                accSplit[dof_of( e, s )][col_of( e, c )] += lo;
                accSplit[dof_of( e, s )][col_of( e, c )] += hi;
            }
    for( auto& r : accSplit )
        for( auto& cv : r.second )
            rowsSplit[r.first].emplace_back( cv.first, cv.second );
    for( auto& r : acc )
        for( auto& cv : r.second )
            rows[r.first].emplace_back( cv.first, cv.second );
}

void test_directory_and_assembly()
{
    int rank = 0, size = 1;
#ifdef MOAB_HAVE_MPI
    MPI_Comm_rank( MPI_COMM_WORLD, &rank );
    MPI_Comm_size( MPI_COMM_WORLD, &size );
    Core mb;
    ParallelComm pcomm( &mb, MPI_COMM_WORLD );
#endif

    // Elements of this rank, round-robin.
    std::vector< int > myelems;
    for( int e = 0; e < NELEM; ++e )
        if( e % size == rank ) myelems.push_back( e );

    // Local DoF slots, in element order: slot (i,s) <-> DoF dof_of(myelems[i], s).
    std::vector< int > gdofs;
    for( int e : myelems )
        for( int s = 0; s < NP; ++s )
            gdofs.push_back( dof_of( e, s ) );

    SharedDofDirectory dir;
#ifdef MOAB_HAVE_MPI
    CHECK_ERR( dir.build( gdofs, &pcomm ) );
#else
    CHECK_ERR( dir.build( gdofs ) );
#endif

    // --- directory invariants -------------------------------------------------------------
    for( size_t iu = 0; iu < dir.num_unique(); ++iu )
    {
        const int ns = dir.num_sharers( iu );
        CHECK( ns >= 1 );
        // sharer list ascending, contains me, owner is the minimum
        for( int k = 1; k < ns; ++k )
            CHECK( dir.sharers( iu )[k - 1] < dir.sharers( iu )[k] );
        CHECK( std::find( dir.sharers( iu ), dir.sharers( iu ) + ns, rank ) != dir.sharers( iu ) + ns );
        CHECK_EQUAL( dir.owner( iu ), dir.sharers( iu )[0] );
        // a DoF interior to an element can only be on one rank
        const int g = dir.unique_gdofs()[iu];
        if( g % ( NP - 1 ) != 0 ) CHECK_EQUAL( 1, ns );
    }
    CHECK_EQUAL( (long)ndofs_total(), dir.global_num_dofs() );

    // --- assembly against the serial reference --------------------------------------------
    std::vector< double > refNodal;
    std::map< int, std::vector< std::pair< int, double > > > refRows, refRowsSplit;
    reference( refNodal, refRows, refRowsSplit );

    // Add the element terms in reverse element order to prove the result does not depend on the
    // order they were handed to the assembler.
    GllRowAssembler asm1, asm2, asm3;
    for( size_t i = 0; i < myelems.size(); ++i )
    {
        const int e = myelems[i];
        const int j = (int)myelems.size() - 1 - (int)i;
        for( int s = 0; s < NP; ++s )
        {
            // slot s: the nodal sum runs slot-major (GenerateUniqueJacobian's loop order)
            asm1.add_nodal( dof_of( e, s ), e + 1, nodal_value( e, s ), s );
            asm2.add_nodal( dof_of( myelems[j], s ), myelems[j] + 1, nodal_value( myelems[j], s ), s );
            for( int c = 0; c < NCOL; ++c )
            {
                asm1.add_row( dof_of( e, s ), e + 1, col_of( e, c ), row_value( e, s, c ) );
                asm2.add_row( dof_of( myelems[j], s ), myelems[j] + 1, col_of( myelems[j], NCOL - 1 - c ),
                              row_value( myelems[j], s, NCOL - 1 - c ) );
                // The same entry fed as two overlap pieces of one (source, target) pair, staged
                // in reverse piece order: both must be kept (distinct piece indices, not a ghost
                // duplicate -- were pidx dropped from the identity, sum_run would see one term
                // twice with different values and fail) and summed in piece order, 0.25 v first.
                // The source element of the piece carries the element's own id, as it does in
                // the kernels, so the canonical order over a shared DoF is elements ascending.
                const double v = row_value( e, s, c );
                asm3.add_row_piece( dof_of( e, s ), col_of( e, c ), e + 1, e + 1, 1, 0.75 * v );
                asm3.add_row_piece( dof_of( e, s ), col_of( e, c ), e + 1, e + 1, 0, 0.25 * v );
            }
        }
    }

    std::vector< double > nodal1, nodal2;
    std::map< int, std::vector< std::pair< int, double > > > rows1, rows2, rows3;
#ifdef MOAB_HAVE_MPI
    CHECK_ERR( asm1.assemble_nodal( dir, &pcomm, nodal1 ) );
    CHECK_ERR( asm2.assemble_nodal( dir, &pcomm, nodal2 ) );
    CHECK_ERR( asm1.assemble_rows( dir, &pcomm, rows1 ) );
    CHECK_ERR( asm2.assemble_rows( dir, &pcomm, rows2 ) );
    CHECK_ERR( asm3.assemble_rows( dir, &pcomm, rows3 ) );
#else
    CHECK_ERR( asm1.assemble_nodal( dir, nodal1 ) );
    CHECK_ERR( asm2.assemble_nodal( dir, nodal2 ) );
    CHECK_ERR( asm1.assemble_rows( dir, rows1 ) );
    CHECK_ERR( asm2.assemble_rows( dir, rows2 ) );
    CHECK_ERR( asm3.assemble_rows( dir, rows3 ) );
#endif

    // nodal: bitwise equal to the reference, on every rank holding the DoF, and independent of
    // the order the terms were added
    for( size_t iu = 0; iu < dir.num_unique(); ++iu )
    {
        const int g = dir.unique_gdofs()[iu];
        CHECK( refNodal[g] == nodal1[iu] );  // bitwise: this is the whole point
        CHECK( nodal1[iu] == nodal2[iu] );
    }

    // rows: owned rows bitwise equal to the reference, columns ascending
    int nOwnedRows = 0;
    for( const auto& r : rows1 )
    {
        nOwnedRows++;
        const std::vector< std::pair< int, double > >& got = r.second;
        const std::vector< std::pair< int, double > >& exp = refRows[r.first];
        CHECK_EQUAL( (int)exp.size(), (int)got.size() );
        for( size_t k = 0; k < got.size(); ++k )
        {
            if( k ) CHECK( got[k - 1].first < got[k].first );
            CHECK_EQUAL( exp[k].first, got[k].first );
            CHECK( exp[k].second == got[k].second );
        }
        auto it2 = rows2.find( r.first );
        CHECK( it2 != rows2.end() );
        for( size_t k = 0; k < got.size(); ++k )
            CHECK( got[k].second == it2->second[k].second );
        // staged pieces: same column set, and each entry bitwise equal to the reference summed
        // piece by piece -- so both pieces survived and were added in piece order. Splitting an
        // element's term in two is only a re-association, so the value stays within an ulp of
        // the unsplit one; it is not equal to it, and must not be asserted to be.
        auto it3 = rows3.find( r.first );
        CHECK( it3 != rows3.end() );
        const std::vector< std::pair< int, double > >& expSplit = refRowsSplit[r.first];
        CHECK_EQUAL( (int)got.size(), (int)it3->second.size() );
        CHECK_EQUAL( (int)got.size(), (int)expSplit.size() );
        for( size_t k = 0; k < got.size(); ++k )
        {
            CHECK_EQUAL( got[k].first, it3->second[k].first );
            CHECK_EQUAL( expSplit[k].first, it3->second[k].first );
            CHECK( expSplit[k].second == it3->second[k].second );
            const double v = got[k].second;
            CHECK( fabs( it3->second[k].second - v ) <= 2.0 * std::numeric_limits< double >::epsilon() * fabs( v ) );
        }
    }
    // every DoF owned exactly once across the ranks
    CHECK_EQUAL( (int)dir.num_owned(), nOwnedRows );
    int totalOwned = nOwnedRows;
#ifdef MOAB_HAVE_MPI
    int loc = nOwnedRows;
    MPI_Allreduce( &loc, &totalOwned, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD );
#endif
    CHECK_EQUAL( ndofs_total(), totalOwned );

    // Delivery to all sharers: every local DoF gets a row (owned or not), and it is the same
    // bitwise-reference row the owner gets -- this is what lets each rank apply its own copy
    // without a reduction afterwards.
    std::map< int, std::vector< std::pair< int, double > > > rowsAll;
#ifdef MOAB_HAVE_MPI
    CHECK_ERR( asm1.assemble_rows( dir, &pcomm, rowsAll, GllRowAssembler::Delivery::AllSharers ) );
#else
    CHECK_ERR( asm1.assemble_rows( dir, rowsAll, GllRowAssembler::Delivery::AllSharers ) );
#endif
    CHECK_EQUAL( (int)dir.num_unique(), (int)rowsAll.size() );
    for( size_t iu = 0; iu < dir.num_unique(); ++iu )
    {
        const int g = dir.unique_gdofs()[iu];
        auto it     = rowsAll.find( g );
        CHECK( it != rowsAll.end() );
        const std::vector< std::pair< int, double > >& exp = refRows[g];
        CHECK_EQUAL( (int)exp.size(), (int)it->second.size() );
        for( size_t k = 0; k < exp.size(); ++k )
        {
            CHECK_EQUAL( exp[k].first, it->second[k].first );
            CHECK( exp[k].second == it->second[k].second );
        }
        // and the owner's copy from the owner-only delivery is that same row
        if( dir.is_owned( iu ) )
        {
            auto it1 = rows1.find( g );
            CHECK( it1 != rows1.end() );
            for( size_t k = 0; k < exp.size(); ++k ) CHECK( it1->second[k].second == it->second[k].second );
        }
    }
}

/// A replicated element -- what the ghost provider produces, where a boundary element is
/// computed by every rank holding a copy -- must be counted once, so the assembled values are
/// the same as when each element is added exactly once.
void test_replicated_elements()
{
    int rank = 0, size = 1;
#ifdef MOAB_HAVE_MPI
    MPI_Comm_rank( MPI_COMM_WORLD, &rank );
    MPI_Comm_size( MPI_COMM_WORLD, &size );
    Core mb;
    ParallelComm pcomm( &mb, MPI_COMM_WORLD );
#endif
    std::vector< int > myelems;
    for( int e = 0; e < NELEM; ++e )
        if( e % size == rank ) myelems.push_back( e );
    // also take a copy of each neighbour element, as a ghost layer would
    std::vector< int > withGhosts( myelems );
    for( int e : myelems )
    {
        if( e > 0 ) withGhosts.push_back( e - 1 );
        if( e + 1 < NELEM ) withGhosts.push_back( e + 1 );
    }
    std::sort( withGhosts.begin(), withGhosts.end() );
    withGhosts.erase( std::unique( withGhosts.begin(), withGhosts.end() ), withGhosts.end() );

    std::vector< int > gdofs;
    for( int e : withGhosts )
        for( int s = 0; s < NP; ++s )
            gdofs.push_back( dof_of( e, s ) );

    SharedDofDirectory dir;
    GllRowAssembler asmG;
    for( int e : withGhosts )
        for( int s = 0; s < NP; ++s )
        {
            asmG.add_nodal( dof_of( e, s ), e + 1, nodal_value( e, s ) );
            for( int c = 0; c < NCOL; ++c )
                asmG.add_row( dof_of( e, s ), e + 1, col_of( e, c ), row_value( e, s, c ) );
        }

    std::vector< double > nodal;
    std::map< int, std::vector< std::pair< int, double > > > rows;
#ifdef MOAB_HAVE_MPI
    CHECK_ERR( dir.build( gdofs, &pcomm ) );
    CHECK_ERR( asmG.assemble_nodal( dir, &pcomm, nodal ) );
    CHECK_ERR( asmG.assemble_rows( dir, &pcomm, rows ) );
#else
    CHECK_ERR( dir.build( gdofs ) );
    CHECK_ERR( asmG.assemble_nodal( dir, nodal ) );
    CHECK_ERR( asmG.assemble_rows( dir, rows ) );
#endif

    std::vector< double > refNodal;
    std::map< int, std::vector< std::pair< int, double > > > refRows, refRowsSplitUnused;
    reference( refNodal, refRows, refRowsSplitUnused );
    for( size_t iu = 0; iu < dir.num_unique(); ++iu )
        CHECK( refNodal[dir.unique_gdofs()[iu]] == nodal[iu] );
    for( const auto& r : rows )
    {
        const std::vector< std::pair< int, double > >& exp = refRows[r.first];
        CHECK_EQUAL( (int)exp.size(), (int)r.second.size() );
        for( size_t k = 0; k < r.second.size(); ++k )
            CHECK( exp[k].second == r.second[k].second );
    }
}

int main( int argc, char** argv )
{
#ifdef MOAB_HAVE_MPI
    MPI_Init( &argc, &argv );
#else
    (void)argc;
    (void)argv;
#endif
    int result = RUN_TEST( test_directory_and_assembly );
    result += RUN_TEST( test_replicated_elements );
#ifdef MOAB_HAVE_MPI
    MPI_Finalize();
#endif
    return result;
}
