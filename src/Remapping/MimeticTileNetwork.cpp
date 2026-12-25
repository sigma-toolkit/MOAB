/** \file MimeticTileNetwork.cpp
 * Messages and dense eliminations of HarmonicTileSolver (see MimeticTileSolver.hpp).
 */
#include "MimeticTileSolver.hpp"

#ifdef MOAB_HAVE_EIGEN3

#include <algorithm>
#ifdef MOAB_HAVE_MPI
#include "moab/ParallelComm.hpp"
#endif

namespace moab
{
namespace mimetic_tiles
{

    RankComm::RankComm( ParallelComm* pcomm )
        : rank( 0 ), size( 1 )
#ifdef MOAB_HAVE_MPI
          ,
          comm_( pcomm ? pcomm->comm() : MPI_COMM_NULL )
#endif
    {
#ifdef MOAB_HAVE_MPI
        if( !pcomm ) return;
        rank = static_cast< int >( pcomm->rank() );
        size = static_cast< int >( pcomm->size() );
#else
        (void)pcomm;
#endif
    }

    void RankComm::exchange( std::vector< Packer >& out,
                             std::vector< std::uint64_t >& in,
                             std::vector< size_t >* starts ) const
    {
        if( starts ) starts->assign( static_cast< size_t >( size ) + 1, 0 );
        if( size == 1 )
        {
            in.swap( out[0].words );
            if( starts ) ( *starts )[1] = in.size();
            return;
        }
#ifdef MOAB_HAVE_MPI
        // Counts are in blocks of 1024 words once a message exceeds MPI's int range.
        std::vector< long long > words( size ), incoming( size );
        long long total = 0, most = 0;
        for( int p = 0; p < size; ++p )
            total += words[p] = static_cast< long long >( out[p].words.size() );
        MPI_Alltoall( words.data(), 1, MPI_LONG_LONG, incoming.data(), 1, MPI_LONG_LONG, comm_ );
        long long received = 0;
        for( int p = 0; p < size; ++p )
            received += incoming[p];
        total = std::max( total, received ) + 1024LL * size;
        MPI_Allreduce( &total, &most, 1, MPI_LONG_LONG, MPI_MAX, comm_ );
        const long long chunk = most > 2147483647LL ? 1024 : 1;
        MPI_Datatype type;
        MPI_Type_contiguous( static_cast< int >( chunk ), MPI_UINT64_T, &type );
        MPI_Type_commit( &type );
        std::vector< int > ns( size ), nr( size ), ds( size + 1, 0 ), dr( size + 1, 0 );
        for( int p = 0; p < size; ++p )
        {
            ns[p]     = static_cast< int >( ( words[p] + chunk - 1 ) / chunk );
            nr[p]     = static_cast< int >( ( incoming[p] + chunk - 1 ) / chunk );
            ds[p + 1] = ds[p] + ns[p];
            dr[p + 1] = dr[p] + nr[p];
        }
        std::vector< std::uint64_t > flat( static_cast< size_t >( ds[size] ) * chunk );
        for( int p = 0; p < size; ++p )
        {
            std::copy( out[p].words.begin(), out[p].words.end(), flat.begin() + ds[p] * chunk );
            std::vector< std::uint64_t >().swap( out[p].words );
        }
        std::vector< std::uint64_t > got( static_cast< size_t >( dr[size] ) * chunk );
        MPI_Alltoallv( flat.data(), ns.data(), ds.data(), type, got.data(), nr.data(), dr.data(), type, comm_ );
        MPI_Type_free( &type );
        size_t at = 0;
        for( int p = 0; p < size; ++p )
        {
            std::copy( got.begin() + dr[p] * chunk, got.begin() + dr[p] * chunk + incoming[p], got.begin() + at );
            if( starts ) ( *starts )[p] = at;
            at += static_cast< size_t >( incoming[p] );
        }
        got.resize( at );
        if( starts ) ( *starts )[size] = at;
        in.swap( got );
#endif
    }

    std::vector< std::uint64_t > RankComm::gather( const std::vector< std::uint64_t >& mine ) const
    {
        if( size == 1 ) return mine;
        std::vector< std::uint64_t > all;
#ifdef MOAB_HAVE_MPI
        const int n = static_cast< int >( mine.size() );
        std::vector< int > counts( size ), at( size + 1, 0 );
        MPI_Allgather( &n, 1, MPI_INT, counts.data(), 1, MPI_INT, comm_ );
        for( int p = 0; p < size; ++p )
            at[p + 1] = at[p] + counts[p];
        all.resize( at[size] );
        MPI_Allgatherv( mine.data(), n, MPI_UINT64_T, all.data(), counts.data(), at.data(), MPI_UINT64_T, comm_ );
#endif
        return all;
    }

    void RankComm::broadcast( std::vector< double >& values, int root ) const
    {
#ifdef MOAB_HAVE_MPI
        if( size > 1 ) MPI_Bcast( values.data(), static_cast< int >( values.size() ), MPI_DOUBLE, root, comm_ );
#else
        (void)values;
        (void)root;
#endif
    }

    long RankComm::sum( long value ) const
    {
        long total = value;
#ifdef MOAB_HAVE_MPI
        if( size > 1 ) MPI_Allreduce( &value, &total, 1, MPI_LONG, MPI_SUM, comm_ );
#endif
        return total;
    }

    void Network::add( const Network& other, const std::vector< int >& at )
    {
        size_t k = 0;
        for( int i = 0; i < other.n; ++i )
        {
            ground[at[i]] += other.ground[i];
            for( int j = i + 1; j < other.n; ++j, ++k )
                if( other.coupling[k] != 0.0 ) add( at[i], at[j], other.coupling[k] );
        }
    }

    bool Network::grounded() const
    {
        for( size_t i = 0; i < ground.size(); ++i )
            if( ground[i] > 0.0 ) return true;
        return false;
    }

    namespace
    {
        const int PANEL    = 32;   // pivots eliminated together; also the height of the blocks of SpreadRows
        const int CACHED   = 512;  // entries of a row updated in one go
        const int THREADED = 400;  // nodes from which threads pay off

        // Pivot rows of one panel. Entry j of a row is at [j], for j > the row's own index.
        struct Panel
        {
            int first, last;                              // pivots
            std::vector< std::vector< double > > before;  // each row before the division by its pivot
            std::vector< const double* > rows;            // and after it
        };

        // row[j] += sum over the pivots q of before[q][i] * rows[q][j], always in groups of four. Every
        // caller goes through here, so that an entry sees the same operations wherever its row is.
        void update_row( const Panel& p, int i, double* row, int from, int to )
        {
            int q = p.first;
            for( ; q + 4 <= p.last; q += 4 )
            {
                const int k    = q - p.first;
                const double a = p.before[k][i], b = p.before[k + 1][i], c = p.before[k + 2][i], d = p.before[k + 3][i];
                if( a == 0.0 && b == 0.0 && c == 0.0 && d == 0.0 ) continue;
                const double *x = p.rows[k], *y = p.rows[k + 1], *z = p.rows[k + 2], *w = p.rows[k + 3];
                for( int j = from; j < to; ++j )
                    row[j] += a * x[j] + b * y[j] + c * z[j] + d * w[j];
            }
            for( ; q < p.last; ++q )
            {
                const double a = p.before[q - p.first][i];
                if( a == 0.0 ) continue;
                const double* x = p.rows[q - p.first];
                for( int j = from; j < to; ++j )
                    row[j] += a * x[j];
            }
        }

        // Divide row i by its pivot, the sum of its couplings, and pass its ground on. Returns 1 / pivot,
        // or 0 for a zero pivot.
        double divide( int i, int n, double* row, std::vector< double >& ground )
        {
            const double g = ground[i];
            double pivot   = g;
            for( int j = i + 1; j < n; ++j )
                pivot += row[j];
            if( !( pivot > 0.0 ) ) return 0.0;
            for( int j = i + 1; j < n; ++j )
                row[j] /= pivot;
            if( g != 0.0 )
                for( int j = i + 1; j < n; ++j )
                    ground[j] += row[j] * g;
            return 1.0 / pivot;
        }

        // Finish pivot row i: earlier pivots of its panel, then the division.
        void finish_pivot( Panel& p,
                           int i,
                           int n,
                           double* row,
                           std::vector< double >& ground,
                           std::vector< double >& inverse )
        {
            for( int q = p.first; q < i; ++q )
            {
                const double a = p.before[q - p.first][i];
                if( a == 0.0 ) continue;
                const double* x = p.rows[q - p.first];
                for( int j = i + 1; j < n; ++j )
                    row[j] += a * x[j];
            }
            std::copy( row + i + 1, row + n, p.before[i - p.first].begin() + i + 1 );
            p.rows[i - p.first] = row;
            inverse[i]          = divide( i, n, row, ground );
        }

        Panel make_panel( int n )
        {
            Panel p;
            p.first = p.last = 0;
            p.before.assign( PANEL, std::vector< double >( n, 0.0 ) );
            p.rows.assign( PANEL, NULL );
            return p;
        }
    }  // namespace

    void eliminate( Network& network, int k, std::vector< double >& inverse )
    {
        const int n = network.n;
        inverse.assign( k, 0.0 );
        Panel p            = make_panel( n );
        double* const base = network.coupling.data();
        for( p.first = 0; p.first < k; p.first = p.last )
        {
            p.last = std::min( k, p.first + PANEL );
            for( int i = p.first; i < p.last; ++i )
                finish_pivot( p, i, n, base + packed_row( n, i ), network.ground, inverse );
#pragma omp parallel for schedule( dynamic ) if( n - p.last > THREADED )
            for( int from = p.last + 1; from < n; from += CACHED )
            {
                const int to = std::min( n, from + CACHED );
                for( int i = p.last; i < to - 1; ++i )
                    update_row( p, i, base + packed_row( n, i ), std::max( from, i + 1 ), to );
            }
        }
    }

    int SpreadRows::height()
    {
        return PANEL;
    }

    void SpreadRows::create( int nodes, int num_rows, const RankComm& comm )
    {
        n     = nodes;
        count = num_rows;
        rows.clear();
        starts.clear();
        size_t at = 0;
        for( int r = 0; r < num_rows; ++r )
            if( rank_of( r, shift, comm.size ) == comm.rank )
            {
                rows.push_back( r );
                starts.push_back( at );
                at += static_cast< size_t >( n - 1 - r );
            }
        values.assign( at, 0.0 );
    }

    void eliminate_spread( const RankComm& comm,
                           SpreadRows& front,
                           std::vector< double >& ground,
                           int k,
                           std::vector< double >& inverse )
    {
        const int n = front.n;
        inverse.assign( k, 0.0 );
        Panel p = make_panel( n );
        std::vector< std::vector< double > > divided( PANEL, std::vector< double >( n, 0.0 ) );
        std::vector< double > message;
        size_t next = 0;  // first local row that is not a finished pivot
        for( p.first = 0; p.first < k; p.first = p.last )
        {
            p.last         = std::min( k, p.first + PANEL );
            const int root = SpreadRows::rank_of( p.first, front.shift, comm.size );
            const int len = n - p.first - 1, count = p.last - p.first;
            message.assign( static_cast< size_t >( count ) * len, 0.0 );
            if( comm.rank == root )
            {
                std::vector< double > scratch_ground( ground ), scratch_inverse( k );
                for( int i = p.first; i < p.last; ++i, ++next )
                {
                    finish_pivot( p, i, n, front.values.data() + front.starts[next] - i - 1, scratch_ground,
                                  scratch_inverse );
                    const int q = i - p.first;
                    std::copy( p.before[q].begin() + i + 1, p.before[q].end(),
                               message.begin() + static_cast< size_t >( q ) * len + q );
                }
            }
            comm.broadcast( message, root );
            for( int i = p.first; i < p.last; ++i )
            {
                const int q = i - p.first;
                std::copy( message.begin() + static_cast< size_t >( q ) * len + q,
                           message.begin() + static_cast< size_t >( q + 1 ) * len, p.before[q].begin() + i + 1 );
                std::copy( p.before[q].begin() + i + 1, p.before[q].end(), divided[q].begin() + i + 1 );
                p.rows[q]  = divided[q].data();
                inverse[i] = divide( i, n, divided[q].data(), ground );
            }
#pragma omp parallel for schedule( dynamic, 8 ) if( n - p.last > THREADED )
            for( size_t r = next; r < front.rows.size(); ++r )
            {
                const int i = front.rows[r];
                update_row( p, i, front.values.data() + front.starts[r] - i - 1, i + 1, n );
            }
        }
    }

    void RimNetwork::pack( Packer& out, bool with_couplings ) const
    {
        out.put( static_cast< std::uint64_t >( cells.size() ) );
        for( size_t i = 0; i < cells.size(); ++i )
        {
            out.put( cells[i].key );
            out.put( cells[i].gid );
            out.put( cells[i].edges );
            out.put( cells[i].nearby );
        }
        out.put( spread );
        out.put( network.n );
        out.put( network.ground );
        out.put( with_couplings ? network.coupling : std::vector< double >() );
    }

    void RimNetwork::unpack( Unpacker& in )
    {
        std::uint64_t n = 0;
        in.get( n );
        cells.resize( n );
        for( size_t i = 0; i < cells.size(); ++i )
        {
            in.get( cells[i].key );
            in.get( cells[i].gid );
            in.get( cells[i].edges );
            in.get( cells[i].nearby );
        }
        in.get( spread );
        in.get( network.n );
        in.get( network.ground );
        in.get( network.coupling );
    }

    size_t RimNetwork::bytes() const
    {
        size_t total = sizeof( RimNetwork ) + ( network.coupling.size() + network.ground.size() ) * sizeof( double );
        for( size_t i = 0; i < cells.size(); ++i )
            total += sizeof( RimCell ) + ( cells[i].edges.size() + cells[i].nearby.size() ) * sizeof( Key );
        return total;
    }

    void Block::pack( Packer& out ) const
    {
        out.put( box );
        out.put( inner );
        out.put( rim );
        out.put( spread );
        out.put( count );
        out.put( gids );
        out.put( edges );
        out.put( rows );
        out.put( inverse );
        out.put( own );
        out.put( own_start );
        out.put( own_leaves );
        out.put( static_cast< std::uint64_t >( children.size() ) );
        for( size_t i = 0; i < children.size(); ++i )
        {
            out.put( children[i].box );
            out.put( children[i].grounded );
            out.put( children[i].at );
        }
    }

    void Block::unpack( Unpacker& in )
    {
        in.get( box );
        in.get( inner );
        in.get( rim );
        in.get( spread );
        in.get( count );
        in.get( gids );
        in.get( edges );
        in.get( rows );
        in.get( inverse );
        in.get( own );
        in.get( own_start );
        in.get( own_leaves );
        std::uint64_t n = 0;
        in.get( n );
        children.resize( n );
        for( size_t i = 0; i < children.size(); ++i )
        {
            in.get( children[i].box );
            in.get( children[i].grounded );
            in.get( children[i].at );
        }
    }

    namespace
    {
        size_t part_bytes( const std::vector< Part >& parts )
        {
            size_t total = 0;
            for( size_t i = 0; i < parts.size(); ++i )
                total += sizeof( Part ) + parts[i].at.size() * sizeof( int );
            return total;
        }
    }  // namespace

    size_t Block::bytes() const
    {
        return sizeof( Block ) + ( gids.size() + own.size() ) * sizeof( long ) + edges.size() * sizeof( LeafEdge ) +
               ( rows.size() + inverse.size() ) * sizeof( double ) + own_start.size() * sizeof( int ) +
               own_leaves.size() * sizeof( Key ) + part_bytes( children );
    }

    size_t ClosedTile::bytes() const
    {
        return sizeof( ClosedTile ) + rim.size() * sizeof( long ) + rim_at.size() * sizeof( int ) +
               ( rows.size() + inverse.size() ) * sizeof( double ) + part_bytes( parts );
    }

}  // namespace mimetic_tiles
}  // namespace moab

#endif
