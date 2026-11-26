/*
 * ParCommGraph.cpp
 *
 */

#include <cstdlib>
#include <deque>
#include <functional>
#include <limits>
#include <queue>
#include <cstring>

#include "moab/ParCommGraph.hpp"

#include <algorithm>
#include <memory>
// we need to recompute adjacencies for merging to work
#include "moab/Core.hpp"
#include "AEntityFactory.hpp"

#ifdef MOAB_HAVE_ZOLTAN
#include "moab/ZoltanPartitioner.hpp"
#endif

// #define VERBOSE
// #define GRAPH_INFO

namespace moab
{
// Messages that a task of the joint communicator sends to itself (mesh parts and tag values between the
// sender and receiver sides of the same task) do not go through MPI: the packed buffer is queued here and the
// receive on the same task unpacks it directly. The queues are keyed by communicator and message tag and are
// first in, first out, as MPI matches messages from one source; as with MPI, the send has to come first.
namespace
{
typedef std::pair< MPI_Fint, int > SelfMessageKey;
std::map< SelfMessageKey, std::deque< ParallelComm::Buffer* > >& self_messages()
{
    static std::map< SelfMessageKey, std::deque< ParallelComm::Buffer* > > queues;
    return queues;
}
}  // namespace

void ParCommGraph::post_to_self( MPI_Comm jcomm, int mtag, ParallelComm::Buffer* buffer )
{
    self_messages()[SelfMessageKey( MPI_Comm_c2f( jcomm ), mtag )].push_back( buffer );
}

ParallelComm::Buffer* ParCommGraph::take_from_self( MPI_Comm jcomm, int mtag )
{
    std::map< SelfMessageKey, std::deque< ParallelComm::Buffer* > >::iterator it =
        self_messages().find( SelfMessageKey( MPI_Comm_c2f( jcomm ), mtag ) );
    if( it == self_messages().end() || it->second.empty() ) return NULL;
    ParallelComm::Buffer* buffer = it->second.front();
    it->second.pop_front();
    if( it->second.empty() ) self_messages().erase( it );
    return buffer;
}

// send a packed buffer (its first int is its size) to a task of the joint communicator: to this task, it is
// queued (ownership moves to the receive); to another task, it is sent with a nonblocking send and kept,
// with its request, until release_send_buffers
ErrorCode ParCommGraph::send_buffer( MPI_Comm jcomm,
                                     int mtag,
                                     int dest,
                                     ParallelComm::Buffer* buffer,
                                     int size_buffer,
                                     int& indexReq )
{
    // to itself, as MPI matches it: the rank in the communicator used for the message
    int myRank = -1;
    if( MPI_SUCCESS != MPI_Comm_rank( jcomm, &myRank ) )
    {
        delete buffer;
        return MB_FAILURE;
    }
    if( dest == myRank )
    {
        post_to_self( jcomm, mtag, buffer );
        return MB_SUCCESS;
    }
    int ierr = MPI_Isend( buffer->mem_ptr, size_buffer, MPI_UNSIGNED_CHAR, dest, mtag, jcomm, &sendReqs[indexReq] );
    if( ierr != MPI_SUCCESS )
    {
        delete buffer;
        return MB_FAILURE;
    }
    indexReq++;
    localSendBuffs.push_back( buffer );
    return MB_SUCCESS;
}

// receive a packed buffer from a task of the joint communicator; size_buffer < 0: size not known, probe for
// it. The returned buffer is owned by the caller, its buff_ptr just after the leading size int
ErrorCode ParCommGraph::receive_buffer( MPI_Comm jcomm,
                                        int mtag,
                                        int source,
                                        int size_buffer,
                                        ParallelComm::Buffer*& buffer )
{
    buffer     = NULL;
    int myRank = -1;
    if( MPI_SUCCESS != MPI_Comm_rank( jcomm, &myRank ) ) return MB_FAILURE;
    if( source == myRank )
    {
        buffer = take_from_self( jcomm, mtag );
        if( NULL == buffer )
            MB_SET_ERR( MB_FAILURE, "no message from this task to itself (tag " << mtag
                                                                                << "); the send has to come first" );
        // as MPI_Recv: a longer message than expected is an error (truncation), a shorter one is not
        if( size_buffer >= 0 && *( (int*)buffer->mem_ptr ) > size_buffer )
        {
            const int sent = *( (int*)buffer->mem_ptr );
            delete buffer;
            buffer = NULL;
            MB_SET_ERR( MB_FAILURE, "message from this task to itself has " << sent << " bytes, more than the "
                                                                             << size_buffer << " expected" );
        }
        buffer->reset_ptr( sizeof( int ) );
        return MB_SUCCESS;
    }
    MPI_Status status;
    int ierr;
    if( size_buffer < 0 )
    {
        ierr = MPI_Probe( source, mtag, jcomm, &status );
        if( ierr != MPI_SUCCESS ) MB_SET_ERR( MB_FAILURE, "MPI_Probe failed, error " << ierr );
        ierr = MPI_Get_count( &status, MPI_UNSIGNED_CHAR, &size_buffer );
        if( ierr != MPI_SUCCESS ) MB_SET_ERR( MB_FAILURE, "MPI_Get_count failed, error " << ierr );
    }
    buffer = new ParallelComm::Buffer( size_buffer );
    ierr   = MPI_Recv( buffer->mem_ptr, size_buffer, MPI_UNSIGNED_CHAR, source, mtag, jcomm, &status );
    if( ierr != MPI_SUCCESS )
    {
        delete buffer;
        buffer = NULL;
        MB_SET_ERR( MB_FAILURE, "MPI_Recv failed, error " << ierr );
    }
    buffer->reset_ptr( sizeof( int ) );
    return MB_SUCCESS;
}

ParCommGraph::ParCommGraph( MPI_Comm joincomm, MPI_Group group1, MPI_Group group2, int coid1, int coid2 )
    : comm( joincomm ), compid1( coid1 ), compid2( coid2 )
{
    // find out the tasks from each group, in the joint communicator
    find_group_ranks( group1, comm, senderTasks );
    find_group_ranks( group2, comm, receiverTasks );

    rootSender = rootReceiver = false;
    rankInGroup1 = rankInGroup2 = rankInJoin = -1;  // not initialized, or not part of the group

    int mpierr = MPI_Group_rank( group1, &rankInGroup1 );
    if( MPI_SUCCESS != mpierr || rankInGroup1 == MPI_UNDEFINED ) rankInGroup1 = -1;

    mpierr = MPI_Group_rank( group2, &rankInGroup2 );
    if( MPI_SUCCESS != mpierr || rankInGroup2 == MPI_UNDEFINED ) rankInGroup2 = -1;

    mpierr = MPI_Comm_rank( comm, &rankInJoin );
    if( MPI_SUCCESS != mpierr )  // it should be a fatal error
        rankInJoin = -1;

    mpierr = MPI_Comm_size( comm, &joinSize );
    if( MPI_SUCCESS != mpierr )  // it should be a fatal error
        joinSize = -1;

    if( 0 == rankInGroup1 ) rootSender = true;
    if( 0 == rankInGroup2 ) rootReceiver = true;
    graph_type = INITIAL_MIGRATE;  // 0
    context_id = -1;
    cover_set  = 0;  // refers to nothing yet
}

// copy constructor will copy only few basic things; split ranges will not be copied
ParCommGraph::ParCommGraph( const ParCommGraph& src )
{
    comm          = src.comm;
    senderTasks   = src.senderTasks;    // these are the sender tasks in joint comm
    receiverTasks = src.receiverTasks;  // these are all the receiver tasks in joint comm
    rootSender    = src.rootSender;
    rootReceiver  = src.rootReceiver;
    rankInGroup1  = src.rankInGroup1;
    rankInGroup2  = src.rankInGroup2;  // group 1 is sender, 2 is receiver
    rankInJoin    = src.rankInJoin;
    joinSize      = src.joinSize;
    compid1       = src.compid1;
    compid2       = src.compid2;
    graph_type    = src.graph_type;
    context_id    = src.context_id;
    cover_set     = src.cover_set;
    return;
}

ParCommGraph::~ParCommGraph()
{
    // Wait on any still-outstanding non-blocking sends; this also nullifies them.
    if( !sendReqs.empty() )
    {
        std::vector< MPI_Status > mult_status( sendReqs.size() );
        MPI_Waitall( static_cast< int >( sendReqs.size() ), sendReqs.data(), mult_status.data() );
        sendReqs.clear();
    }
    // Free any send buffers the caller never released via iMOAB_FreeSenderBuffers.
    for( std::vector< ParallelComm::Buffer* >::iterator vit = localSendBuffs.begin();
         vit != localSendBuffs.end(); ++vit )
        delete( *vit );
    localSendBuffs.clear();
}

// utility to find out the ranks of the processes of a group, with respect to a joint comm,
// which spans for sure the group
// it is used locally (in the constructor), but it can be used as a utility
void ParCommGraph::find_group_ranks( MPI_Group group, MPI_Comm joincomm, std::vector< int >& ranks )
{
    MPI_Group global_grp;
    MPI_Comm_group( joincomm, &global_grp );

    int grp_size;

    MPI_Group_size( group, &grp_size );
    std::vector< int > rks( grp_size );
    ranks.resize( grp_size );

    for( int i = 0; i < grp_size; i++ )
        rks[i] = i;

    MPI_Group_translate_ranks( group, grp_size, rks.data(), global_grp, ranks.data() );
    MPI_Group_free( &global_grp );
    return;
}

ErrorCode ParCommGraph::compute_trivial_partition( std::vector< int >& numElemsPerTaskInGroup1 )
{

    recv_graph.clear();
    recv_sizes.clear();
    sender_graph.clear();
    sender_sizes.clear();

    if( numElemsPerTaskInGroup1.size() != senderTasks.size() )
        return MB_FAILURE;  // each sender has a number of elements that it owns

    // first find out total number of elements to be sent from all senders
    int total_elems = 0;
    int num_senders = (int)senderTasks.size();
    for( size_t k = 0; k < numElemsPerTaskInGroup1.size(); k++ )
        total_elems += numElemsPerTaskInGroup1[k];

    int num_recv = ( (int)receiverTasks.size() );
    // in trivial partition, every receiver should get about total_elems/num_receivers elements
    int num_per_receiver = (int)( total_elems / num_recv );
    int leftover         = total_elems - num_per_receiver * num_recv;

    // receiver k gets quota[k] elements: the first `leftover` receivers one more
    std::vector< int > quota( num_recv );
    for( int k = 0; k < num_recv; k++ )
        quota[k] = num_per_receiver + ( k < leftover ? 1 : 0 );

    // a sender task that is also a receiver task (same task in the joint communicator) keeps as many of its
    // own elements as its receiver quota allows, so they are not moved; later tag transfers between the two
    // sides of that task are then local copies (see send_tag_values)
    std::map< int, int > receiverIndex;  // task in the joint communicator -> index in the receiver group
    for( int k = 0; k < num_recv; k++ )
        receiverIndex[receiverTasks[k]] = k;
    std::vector< int > surplus( numElemsPerTaskInGroup1 );  // elements each sender still has to send
    std::vector< int > deficit( quota );                    // elements each receiver still has to get
    for( int j = 0; j < num_senders; j++ )
    {
        std::map< int, int >::iterator rit = receiverIndex.find( senderTasks[j] );
        if( rit == receiverIndex.end() ) continue;
        const int k    = rit->second;
        const int keep = std::min( surplus[j], deficit[k] );
        if( keep <= 0 ) continue;
        recv_graph[receiverTasks[k]].push_back( senderTasks[j] );
        sender_graph[senderTasks[j]].push_back( receiverTasks[k] );
        recv_sizes[receiverTasks[k]].push_back( keep );
        sender_sizes[senderTasks[j]].push_back( keep );
        surplus[j] -= keep;
        deficit[k] -= keep;
    }

    // the remaining elements fill the remaining quotas in order: the senders' leftovers, concatenated in
    // sender order, are cut into consecutive blocks for the receivers that still need elements, in receiver
    // order; without common tasks this is the contiguous block distribution of all the elements
    int j = 0, k = 0;
    while( j < num_senders && k < num_recv )
    {
        if( 0 == surplus[j] )
        {
            j++;
            continue;
        }
        if( 0 == deficit[k] )
        {
            k++;
            continue;
        }
        const int sizeOverlap = std::min( surplus[j], deficit[k] );
        recv_graph[receiverTasks[k]].push_back( senderTasks[j] );
        sender_graph[senderTasks[j]].push_back( receiverTasks[k] );
        recv_sizes[receiverTasks[k]].push_back( sizeOverlap );
        sender_sizes[senderTasks[j]].push_back( sizeOverlap );
        surplus[j] -= sizeOverlap;
        deficit[k] -= sizeOverlap;
    }

    return MB_SUCCESS;
}

ErrorCode ParCommGraph::pack_receivers_graph( std::vector< int >& packed_recv_array )
{
    // it will basically look at local data, to pack communication graph, each receiver task will
    // have to post receives for each sender task that will send data to it; the array will be
    // communicated to root receiver, and eventually distributed to receiver tasks

    /*
     * packed_array will have receiver, number of senders, then senders, etc
     */
    if( recv_graph.size() < receiverTasks.size() )
    {
        // big problem, we have empty partitions in receive
        std::cout << " WARNING: empty partitions, some receiver tasks will receive nothing.\n";
    }
    for( std::map< int, std::vector< int > >::iterator it = recv_graph.begin(); it != recv_graph.end(); it++ )
    {
        int recv                    = it->first;
        std::vector< int >& senders = it->second;
        packed_recv_array.push_back( recv );
        packed_recv_array.push_back( (int)senders.size() );

        for( int k = 0; k < (int)senders.size(); k++ )
            packed_recv_array.push_back( senders[k] );
    }

    return MB_SUCCESS;
}

ErrorCode ParCommGraph::split_owned_range( int sender_rank, Range& owned )
{
    int senderTask                   = senderTasks[sender_rank];
    std::vector< int >& distribution = sender_sizes[senderTask];
    std::vector< int >& receivers    = sender_graph[senderTask];
    if( distribution.size() != receivers.size() )  //
        return MB_FAILURE;

    Range current = owned;  // get the full range first, then we will subtract stuff, for
    // the following ranges

    Range rleftover = current;
    for( size_t k = 0; k < receivers.size(); k++ )
    {
        Range newr;
        newr.insert( current.begin(), current.begin() + distribution[k] );
        split_ranges[receivers[k]] = newr;

        rleftover = subtract( current, newr );
        current   = rleftover;
    }

    return MB_SUCCESS;
}

// use for this the corresponding tasks and sizes
ErrorCode ParCommGraph::split_owned_range( Range& owned )
{
    if( corr_tasks.size() != corr_sizes.size() )  //
        return MB_FAILURE;

    Range current = owned;  // get the full range first, then we will subtract stuff, for
    // the following ranges

    Range rleftover = current;
    for( size_t k = 0; k < corr_tasks.size(); k++ )
    {
        Range newr;
        newr.insert( current.begin(), current.begin() + corr_sizes[k] );
        split_ranges[corr_tasks[k]] = newr;

        rleftover = subtract( current, newr );
        current   = rleftover;
    }

    return MB_SUCCESS;
}

ErrorCode ParCommGraph::send_graph( MPI_Comm jcomm, std::vector< char >& zoltanBuffer )
{
    if( is_root_sender() )
    {
        int ierr;
        // will need to build a communication graph, because each sender knows now to which receiver
        // to send data the receivers need to post receives for each sender that will send data to
        // them will need to gather on rank 0 on the sender comm, global ranks of sender with
        // receivers to send build communication matrix, each receiver will receive from what sender

        std::vector< int > packed_recv_array;
        ErrorCode rval = pack_receivers_graph( packed_recv_array );
        if( MB_SUCCESS != rval ) return rval;

        // the last integer signals if the Zoltan buffer (serialized RCB cuts) follows in a
        // separate message: 0 for no, 1 for yes
        int size_pack_array = (int)packed_recv_array.size() + 1;
        comm_graph          = packed_recv_array;
        comm_graph.push_back( zoltanBuffer.empty() ? 0 : 1 );
        // deep copy, because zoltanBuffer goes out of scope in the caller before the
        // non-blocking send completes
        zBuff = zoltanBuffer;
        // 1 or 2 requests; the first one with the comm graph, the second with the Zoltan buffer
        sendReqs.resize( zBuff.empty() ? 1 : 2 );
        // do not send the size in advance, because we use probe now
        int mtag = compid2;
        ierr     = MPI_Isend( comm_graph.data(), size_pack_array, MPI_INT, receiver( 0 ), mtag, jcomm,
                              &sendReqs[0] );  // we have to use global communicator
        if( ierr != 0 ) return MB_FAILURE;
        if( !zBuff.empty() )
        {
            // same tag: MPI non-overtaking order guarantees the receiver root gets it right after
            // the graph, and before any mesh part sent later from this task
            ierr = MPI_Isend( zBuff.data(), (int)zBuff.size(), MPI_CHAR, receiver( 0 ), mtag, jcomm, &sendReqs[1] );
            if( ierr != 0 ) return MB_FAILURE;
        }
    }
    return MB_SUCCESS;
}

// diagnostic (MOAB_MIGRATE_STATS set in the environment): how many primary entities stay on their task
// (sender and receiver are the same task of the joint communicator) and how many move, summed over the
// sender group, with the number of messages; printed on the sender root
ErrorCode ParCommGraph::report_migration_stats( ParallelComm* pco )
{
    long local[4] = { 0, 0, 0, 0 };  // entities kept, entities moved, messages to self, messages to others
    for( std::map< int, Range >::iterator it = split_ranges.begin(); it != split_ranges.end(); ++it )
    {
        const bool self = ( it->first == rankInJoin );
        local[self ? 0 : 1] += (long)it->second.size();
        local[self ? 2 : 3] += 1;
    }
    long global[4];
    if( MPI_SUCCESS != MPI_Reduce( local, global, 4, MPI_LONG, MPI_SUM, 0, pco->comm() ) ) return MB_FAILURE;
    if( is_root_sender() )
    {
        const long total = global[0] + global[1];
        std::cout << " migration " << compid1 << " -> " << compid2 << ": " << total << " entities, " << global[0]
                  << " stay on their task (" << ( total ? 100.0 * global[0] / total : 0.0 ) << "%), " << global[1]
                  << " move; messages: " << global[2] << " to self, " << global[3] << " to other tasks\n";
    }
    return MB_SUCCESS;
}

void ParCommGraph::get_sender_distribution( int senderTask, std::vector< int >& receivers, std::vector< int >& sizes )
{
    receivers.clear();
    sizes.clear();
    std::map< int, std::vector< int > >::iterator git = sender_graph.find( senderTask );
    std::map< int, std::vector< int > >::iterator sit = sender_sizes.find( senderTask );
    if( git != sender_graph.end() ) receivers = git->second;
    if( sit != sender_sizes.end() ) sizes = sit->second;
}

// pco has MOAB too get_moab()
// do we need to store "method" as a member variable ?
ErrorCode ParCommGraph::send_mesh_parts( MPI_Comm jcomm, ParallelComm* pco, Range& owned )
{

    ErrorCode rval;
    if( split_ranges.empty() )  // in trivial partition
    {
        rval = split_owned_range( rankInGroup1, owned );
        if( rval != MB_SUCCESS ) return rval;
        // we know this on the sender side:
        corr_tasks = sender_graph[senderTasks[rankInGroup1]];  // copy
        corr_sizes = sender_sizes[senderTasks[rankInGroup1]];  // another copy
    }
    if( std::getenv( "MOAB_MIGRATE_STATS" ) ) MB_CHK_ERR( report_migration_stats( pco ) );
    int mtag     = compid2;
    int indexReq = 0;
    if( is_root_sender() ) indexReq = (int)sendReqs.size();  // we could have 1 or 2 MPI_Request's already
    sendReqs.resize( indexReq + split_ranges.size(), MPI_REQUEST_NULL );
    for( std::map< int, Range >::iterator it = split_ranges.begin(); it != split_ranges.end(); it++ )
    {
        int receiver_proc = it->first;
        Range ents        = it->second;

        // add necessary vertices too
        Range verts;
        rval = pco->get_moab()->get_adjacencies( ents, 0, false, verts, Interface::UNION );
        if( rval != MB_SUCCESS )
        {
            std::cout << " can't get adjacencies. for entities to send\n";
            return rval;
        }
        ents.merge( verts );
        ParallelComm::Buffer* buffer = new ParallelComm::Buffer( ParallelComm::INITIAL_BUFF_SIZE );
        buffer->reset_ptr( sizeof( int ) );
        rval = pco->pack_buffer( ents, false, true, false, -1, buffer );
        if( rval != MB_SUCCESS )
        {
            std::cout << " can't pack buffer for entities to send\n";
            return rval;
        }
        int size_pack = buffer->get_current_size();
        // the receiver gets the size with a probe; a part kept on this task is queued, not sent
        MB_CHK_ERR( send_buffer( jcomm, mtag, receiver_proc, buffer, size_pack, indexReq ) );
    }
    sendReqs.resize( indexReq );  // no request for the parts kept on this task
    return MB_SUCCESS;
}

// this is called on receiver side
ErrorCode ParCommGraph::receive_comm_graph( MPI_Comm jcomm,
                                            ParallelComm* pco,
                                            std::vector< int >& pack_array,
                                            std::vector< char >& zoltanBuffer )
{
    // first, receive from sender_rank 0, the communication graph (matrix), so each receiver
    // knows what data to expect
    MPI_Comm receive = pco->comm();
    int size_pack_array, ierr;
    MPI_Status status;
    if( rootReceiver )
    {
        /*
         * MPI_Probe(
        int source,
        int tag,
        MPI_Comm comm,
        MPI_Status* status)
         *
         */
        int mtag = compid2;
        ierr     = MPI_Probe( sender( 0 ), mtag, jcomm, &status );
        if( 0 != ierr )
        {
            std::cout << " MPI_Probe failure: " << ierr << "\n";
            return MB_FAILURE;
        }
        // get the count of data received from the MPI_Status structure
        ierr = MPI_Get_count( &status, MPI_INT, &size_pack_array );
        if( 0 != ierr )
        {
            std::cout << " MPI_Get_count failure: " << ierr << "\n";
            return MB_FAILURE;
        }
#ifdef VERBOSE
        std::cout << " receive comm graph size: " << size_pack_array << "\n";
#endif
        pack_array.resize( size_pack_array );
        ierr = MPI_Recv( pack_array.data(), size_pack_array, MPI_INT, sender( 0 ), mtag, jcomm, &status );
        if( 0 != ierr ) return MB_FAILURE;
#ifdef VERBOSE
        std::cout << " receive comm graph ";
        for( int k = 0; k < (int)pack_array.size(); k++ )
            std::cout << " " << pack_array[k];
        std::cout << "\n";
#endif
        // the last int tells if the Zoltan buffer follows (sent from the root sender with the same tag);
        // strip it, so that pack_array holds only the packed graph
        if( size_pack_array < 1 ) return MB_FAILURE;
        const int semaphore = pack_array[--size_pack_array];
        pack_array.resize( size_pack_array );
        if( 1 == semaphore )
        {
            ierr = MPI_Probe( sender( 0 ), mtag, jcomm, &status );  // blocking call, to get size
            if( 0 != ierr )
            {
                std::cout << " MPI_Probe failure: " << ierr << "\n";
                return MB_FAILURE;
            }
            int incoming_msg_size;
            ierr = MPI_Get_count( &status, MPI_CHAR, &incoming_msg_size );
            if( 0 != ierr ) return MB_FAILURE;
            zoltanBuffer.resize( incoming_msg_size );
            ierr = MPI_Recv( zoltanBuffer.data(), incoming_msg_size, MPI_CHAR, sender( 0 ), mtag, jcomm, &status );
            if( 0 != ierr )
            {
                std::cout << " MPI_Recv failure: " << ierr << "\n";
                return MB_FAILURE;
            }
        }
    }

    // now broadcast this whole array to all receivers, so they know what to expect
    ierr = MPI_Bcast( &size_pack_array, 1, MPI_INT, 0, receive );
    if( 0 != ierr ) return MB_FAILURE;
    pack_array.resize( size_pack_array );
    ierr = MPI_Bcast( pack_array.data(), size_pack_array, MPI_INT, 0, receive );
    if( 0 != ierr ) return MB_FAILURE;
    return MB_SUCCESS;
}

ErrorCode ParCommGraph::receive_mesh( MPI_Comm jcomm,
                                      ParallelComm* pco,
                                      EntityHandle local_set,
                                      std::vector< int >& senders_local )
{
    ErrorCode rval;
    // we also need to fill corresponding mesh info on the other side
    corr_tasks = senders_local;
    Range newEnts;

    Tag orgSendProcTag;  // this will be a tag set on the received mesh, with info about from what
                         // task / PE the
    // primary element came from, in the joint communicator ; this will be forwarded by coverage
    // mesh
    int defaultInt = -1;  // no processor, so it was not migrated from somewhere else
    MB_CHK_SET_ERR( pco->get_moab()->tag_get_handle( "orig_sending_processor", 1, MB_TYPE_INTEGER, orgSendProcTag,
                                                     MB_TAG_DENSE | MB_TAG_CREAT, &defaultInt ),
                    "can't create original sending processor tag" );
    int mtag = compid2;
    if( !senders_local.empty() )
    {
        for( size_t k = 0; k < senders_local.size(); k++ )
        {
            int sender1 = senders_local[k];
            // the size is not known: probed (from another task), or the queued buffer (from this task)
            ParallelComm::Buffer* buffer = NULL;
            MB_CHK_ERR( receive_buffer( jcomm, mtag, sender1, -1, buffer ) );
            // now unpack the buffer we just received
            Range entities;
            std::vector< std::vector< EntityHandle > > L1hloc, L1hrem;
            std::vector< std::vector< int > > L1p;
            std::vector< EntityHandle > L2hloc, L2hrem;
            std::vector< unsigned int > L2p;

            std::vector< EntityHandle > entities_vec;
            rval = pco->unpack_buffer( buffer->buff_ptr, false, -1, -1, L1hloc, L1hrem, L1p, L2hloc, L2hrem, L2p,
                                       entities_vec );
            delete buffer;
            if( MB_SUCCESS != rval ) return rval;

            std::copy( entities_vec.begin(), entities_vec.end(), range_inserter( entities ) );
            // we have to add them to the local set
            rval = pco->get_moab()->add_entities( local_set, entities );
            if( MB_SUCCESS != rval ) return rval;
            // corr_sizes is the size of primary entities received
            Range verts              = entities.subset_by_dimension( 0 );
            Range local_primary_ents = subtract( entities, verts );
            if( local_primary_ents.empty() )
            {
                // it is possible that all ents sent were vertices (point cloud)
                // then consider primary entities the vertices
                local_primary_ents = verts;
            }
            else
            {
                // set a tag with the original sender for the primary entity
                // will be used later for coverage mesh
                std::vector< int > orig_senders( local_primary_ents.size(), sender1 );
                rval = pco->get_moab()->tag_set_data( orgSendProcTag, local_primary_ents, orig_senders.data() );
            }
            corr_sizes.push_back( (int)local_primary_ents.size() );

            newEnts.merge( entities );
            // make these in split ranges
            split_ranges[sender1] = local_primary_ents;

#ifdef VERBOSE
            std::ostringstream partial_outFile;

            partial_outFile << "part_send_" << sender1 << "."
                            << "recv" << rankInJoin << ".vtk";

            // the mesh contains ghosts too, but they are not part of mat/neumann set
            // write in serial the file, to see what tags are missing
            std::cout << " writing from receiver " << rankInJoin << " from sender " << sender1
                      << " entities: " << entities.size() << std::endl;
            rval = pco->get_moab()->write_file( partial_outFile.str().c_str(), 0, 0, &local_set,
                                                1 );  // everything on local set received
            if( MB_SUCCESS != rval ) return rval;
#endif
        }
    }
    // make sure adjacencies are updated on the new elements

    if( newEnts.empty() )
    {
        // this can happen with some partitioning methods (e.g. restored RCB cuts)
        std::cout << "task:" << rankInGroup2 << " in receiver did not receive any entities \n";
        return MB_SUCCESS;
    }
    // in order for the merging to work, we need to be sure that the adjacencies are updated
    // (created)
    Range local_verts        = newEnts.subset_by_type( MBVERTEX );
    newEnts                  = subtract( newEnts, local_verts );
    Core* mb                 = (Core*)pco->get_moab();
    AEntityFactory* adj_fact = mb->a_entity_factory();
    if( !adj_fact->vert_elem_adjacencies() )
        adj_fact->create_vert_elem_adjacencies();
    else
    {
        for( Range::iterator it = newEnts.begin(); it != newEnts.end(); ++it )
        {
            EntityHandle eh          = *it;
            const EntityHandle* conn = NULL;
            int num_nodes            = 0;
            MB_CHK_ERR( mb->get_connectivity( eh, conn, num_nodes ) );
            adj_fact->notify_create_entity( eh, conn, num_nodes );
        }
    }

    return MB_SUCCESS;
}

// VSM: Why is the communicator never used. Remove the argument ?
ErrorCode ParCommGraph::release_send_buffers()
{
    int ierr, nsize = (int)sendReqs.size();
    std::vector< MPI_Status > mult_status;
    mult_status.resize( sendReqs.size() );
    ierr = MPI_Waitall( nsize, sendReqs.data(), mult_status.data() );

    if( ierr != 0 ) return MB_FAILURE;
    // now we can free all buffers
    comm_graph.clear();
    zBuff.clear();  // Zoltan buffer, sent only with MOAB_PARTITION_ZOLTAN_RCB_GNOMONIC_STORE_CUTS
    std::vector< ParallelComm::Buffer* >::iterator vit;
    for( vit = localSendBuffs.begin(); vit != localSendBuffs.end(); ++vit )
        delete( *vit );
    localSendBuffs.clear();
    sendReqs.clear();
    return MB_SUCCESS;
}

// again, will use the send buffers, for nonblocking sends;
// should be the receives non-blocking too?
ErrorCode ParCommGraph::send_tag_values( MPI_Comm jcomm,
                                         ParallelComm* pco,
                                         Range& owned,
                                         std::vector< Tag >& tag_handles )
{
    // Defensive: drain any send buffers/requests left over from a prior send
    // for which the caller forgot to invoke iMOAB_FreeSenderBuffers. Without
    // this drain, repeated send_tag_values calls without intervening release
    // would leak ParallelComm::Buffer instances and leave stale MPI_Requests.
    if( !localSendBuffs.empty() || !sendReqs.empty() ) release_send_buffers();
    // basically, owned.size() needs to be equal to sum(corr_sizes)
    // get info about the tag size, type, etc
    Core* mb = (Core*)pco->get_moab();
    // get info about the tag
    //! Get the size of the specified tag in bytes
    int total_bytes_per_entity = 0;  // we need to know, to allocate buffers
    ErrorCode rval;
    std::vector< int > vect_bytes_per_tag;
#ifdef VERBOSE
    std::vector< int > tag_sizes;
#endif
    for( size_t i = 0; i < tag_handles.size(); i++ )
    {
        int bytes_per_tag;
        MB_CHK_ERR( mb->tag_get_bytes( tag_handles[i], bytes_per_tag ) );
        int tag_size1;  // length
        MB_CHK_ERR( mb->tag_get_length( tag_handles[i], tag_size1 ) );
        if( graph_type == DOF_BASED )
            bytes_per_tag = bytes_per_tag / tag_size1;  // we know we have one double per tag , per ID sent;
                                                        // could be 8 for double, 4 for int, etc
        total_bytes_per_entity += bytes_per_tag;
        vect_bytes_per_tag.push_back( bytes_per_tag );
#ifdef VERBOSE
        int tag_size;
        MB_CHK_ERR( mb->tag_get_length( tag_handles[i], tag_size ) );
        tag_sizes.push_back( tag_size );
#endif
    }

    int mtag     = compid1 + compid2;  // used as mpi tag to differentiate a little the messages
    int indexReq = 0;
    if( graph_type == INITIAL_MIGRATE )  // original send
    {
        // use the buffers data structure to allocate memory for sending the tags
        sendReqs.resize( split_ranges.size(), MPI_REQUEST_NULL );

        for( std::map< int, Range >::iterator it = split_ranges.begin(); it != split_ranges.end(); it++ )
        {
            int receiver_proc = it->first;
            Range ents        = it->second;  // primary entities, with the tag data
            int size_buffer   = 4 + total_bytes_per_entity *
                                      (int)ents.size();  // hopefully, below 2B; if more, we have a big problem ...
            ParallelComm::Buffer* buffer = new ParallelComm::Buffer( size_buffer );

            buffer->reset_ptr( sizeof( int ) );
            for( size_t i = 0; i < tag_handles.size(); i++ )
            {
                // copy tag data to buffer->buff_ptr, and send the buffer (we could have used
                // regular char arrays)
                MB_CHK_ERR( mb->tag_get_data( tag_handles[i], ents, (void*)( buffer->buff_ptr ) ) );
                // advance the butter
                buffer->buff_ptr += vect_bytes_per_tag[i] * ents.size();
            }
            *( (int*)buffer->mem_ptr ) = size_buffer;
            // int size_pack = buffer->get_current_size(); // debug check

            // to this task: queued, not sent; otherwise kept until release_send_buffers
            MB_CHK_ERR( send_buffer( jcomm, mtag, receiver_proc, buffer, size_buffer, indexReq ) );
        }
    }
    else if( graph_type == COVERAGE )
    {
        // we know that we will need to send some tag data in a specific order
        // first, get the ids of the local elements, from owned Range; arrange the buffer in order
        // of increasing global id
        Tag gidTag = mb->globalId_tag();
        std::vector< int > gids;
        gids.resize( owned.size() );
        MB_CHK_ERR( mb->tag_get_data( gidTag, owned, gids.data() ) );
        std::map< int, EntityHandle > gidToHandle;
        size_t i = 0;
        for( Range::iterator it = owned.begin(); it != owned.end(); it++ )
        {
            EntityHandle eh        = *it;
            gidToHandle[gids[i++]] = eh;
        }
        // now, pack the data and send it
        sendReqs.resize( involved_IDs_map.size(), MPI_REQUEST_NULL );
        for( std::map< int, std::vector< int > >::iterator mit = involved_IDs_map.begin();
             mit != involved_IDs_map.end(); mit++ )
        {
            int receiver_proc        = mit->first;
            std::vector< int >& eids = mit->second;
            int size_buffer          = 4 + total_bytes_per_entity *
                                      (int)eids.size();  // hopefully, below 2B; if more, we have a big problem ...
            ParallelComm::Buffer* buffer = new ParallelComm::Buffer( size_buffer );
            buffer->reset_ptr( sizeof( int ) );
#ifdef VERBOSE
            std::ofstream dbfile;
            std::stringstream outf;
            outf << "from_" << rankInJoin << "_send_to_" << receiver_proc << ".txt";
            dbfile.open( outf.str().c_str() );
            dbfile << "from " << rankInJoin << " send to " << receiver_proc << "\n";
#endif
            // copy tag data to buffer->buff_ptr, and send the buffer (we could have used regular
            // char arrays) pack data by tag, to be consistent with above, even though we loop
            // through the entities for each tag

            for( std::vector< int >::iterator it = eids.begin(); it != eids.end(); it++ )
            {
                int eID         = *it;
                EntityHandle eh = gidToHandle[eID];
                for( i = 0; i < tag_handles.size(); i++ )
                {
                    rval = mb->tag_get_data( tag_handles[i], &eh, 1, (void*)( buffer->buff_ptr ) );
                    if( rval != MB_SUCCESS )
                    {
                        delete buffer;  // free parallel comm buffer first

                        MB_SET_ERR( rval, "Tag get data failed" );
                    }
#ifdef VERBOSE
                    dbfile << "global ID " << eID << " local handle " << mb->id_from_handle( eh ) << " vals: ";
                    double* vals = (double*)( buffer->buff_ptr );
                    for( int kk = 0; kk < tag_sizes[i]; kk++ )
                    {
                        dbfile << " " << *vals;
                        vals++;
                    }
                    dbfile << "\n";
#endif
                    buffer->buff_ptr += vect_bytes_per_tag[i];
                }
            }

#ifdef VERBOSE
            dbfile.close();
#endif
            *( (int*)buffer->mem_ptr ) = size_buffer;
            // int size_pack = buffer->get_current_size(); // debug check
            // to this task: queued, not sent; otherwise kept until release_send_buffers
            MB_CHK_ERR( send_buffer( jcomm, mtag, receiver_proc, buffer, size_buffer, indexReq ) );
        }
    }
    else if( graph_type == DOF_BASED )
    {
        // need to fill up the buffer, in the order desired, send it
        // get all the tags, for all owned entities, and pack the buffers accordingly
        // we do not want to get the tags by entity, it may be too expensive
        std::vector< std::vector< double > > valuesTags;
        valuesTags.resize( tag_handles.size() );
        std::vector< int > perId( tag_handles.size(), 1 );  // doubles per settled id, for each tag
        int bytes_per_id = 0;
        for( size_t i = 0; i < tag_handles.size(); i++ )
        {
            int bytes_per_tag;
            MB_CHK_ERR( mb->tag_get_bytes( tag_handles[i], bytes_per_tag ) );
            valuesTags[i].resize( owned.size() * bytes_per_tag / sizeof( double ) );
            // one double per id for a GLL-node graph, the tag's component count for a cell graph
            // (n_ids_settled is the number of ids this side was settled with)
            if( n_ids_settled > 0 ) perId[i] = std::max< int >( 1, (int)valuesTags[i].size() / n_ids_settled );
            bytes_per_id += perId[i] * (int)sizeof( double );
            // fill the whole array, we will pick up from here
            MB_CHK_ERR( mb->tag_get_data( tag_handles[i], owned, (void*)( valuesTags[i].data() ) ) );
        }
        // now, pack the data and send it
        sendReqs.resize( involved_IDs_map.size(), MPI_REQUEST_NULL );
        for( std::map< int, std::vector< int > >::iterator mit = involved_IDs_map.begin();
             mit != involved_IDs_map.end(); ++mit )
        {
            int receiver_proc                   = mit->first;
            std::vector< int >& eids            = mit->second;
            std::vector< int >& index_in_values = map_index[receiver_proc];
            std::vector< int >& index_ptr       = map_ptr[receiver_proc];  // this is eids.size()+1;
            int size_buffer                     = 4 + bytes_per_id * (int)eids.size();
            ParallelComm::Buffer* buffer = new ParallelComm::Buffer( size_buffer );
            buffer->reset_ptr( sizeof( int ) );
#ifdef VERBOSE
            std::ofstream dbfile;
            std::stringstream outf;
            outf << "from_" << rankInJoin << "_send_to_" << receiver_proc << ".txt";
            dbfile.open( outf.str().c_str() );
            dbfile << "from " << rankInJoin << " send to " << receiver_proc << "\n";
#endif
            // copy tag data to buffer->buff_ptr, and send the buffer
            // pack data by tag, to be consistent with above
            int j = 0;
            for( std::vector< int >::iterator it = eids.begin(); it != eids.end(); it++, j++ )
            {
                int index_in_v = index_in_values[index_ptr[j]];
                for( size_t i = 0; i < tag_handles.size(); i++ )
                {
                    // right now, move just doubles; but it could be any type of tag; the id's
                    // doubles are contiguous in the flat tag array
                    for( int c = 0; c < perId[i]; c++ )
                    {
                        const double value = valuesTags[i][static_cast< size_t >( index_in_v ) * perId[i] + c];
                        std::memcpy( buffer->buff_ptr, &value, sizeof( value ) );
                        buffer->buff_ptr += sizeof( value );
                    }
                }
            };
            *( (int*)buffer->mem_ptr ) = size_buffer;
            // int size_pack = buffer->get_current_size(); // debug check
            // to this task: queued, not sent; otherwise kept until release_send_buffers
            MB_CHK_ERR( send_buffer( jcomm, mtag, receiver_proc, buffer, size_buffer, indexReq ) );
        }
    }
    sendReqs.resize( indexReq );  // no request for the buffers kept on this task
    return MB_SUCCESS;
}

ErrorCode ParCommGraph::receive_tag_values( MPI_Comm jcomm,
                                            ParallelComm* pco,
                                            Range& owned,
                                            std::vector< Tag >& tag_handles )
{
    // opposite to sending, we will use blocking receives
    // basically, owned.size() needs to be equal to sum(corr_sizes)
    // get info about the tag size, type, etc
    Core* mb = (Core*)pco->get_moab();
    // get info about the tag
    //! Get the size of the specified tag in bytes
    ErrorCode rval;
    int total_bytes_per_entity = 0;
    std::vector< int > vect_bytes_per_tag;
#ifdef VERBOSE
    std::vector< int > tag_sizes;
#endif
    for( size_t i = 0; i < tag_handles.size(); i++ )
    {
        int bytes_per_tag;
        MB_CHK_ERR( mb->tag_get_bytes( tag_handles[i], bytes_per_tag ) );
        total_bytes_per_entity += bytes_per_tag;
        vect_bytes_per_tag.push_back( bytes_per_tag );
#ifdef VERBOSE
        int tag_size;
        MB_CHK_ERR( mb->tag_get_length( tag_handles[i], tag_size ) );
        tag_sizes.push_back( tag_size );
#endif
    }

    int mtag = compid1 + compid2;

    if( graph_type == INITIAL_MIGRATE )
    {
        // std::map<int, Range> split_ranges;
        // rval = split_owned_range ( owned);MB_CHK_ERR ( rval );

        // use the buffers data structure to allocate memory for receiving the tags
        for( std::map< int, Range >::iterator it = split_ranges.begin(); it != split_ranges.end(); it++ )
        {
            int sender_proc = it->first;
            Range ents      = it->second;  // primary entities, with the tag data, we will receive
            int size_buffer = 4 + total_bytes_per_entity *
                                      (int)ents.size();  // hopefully, below 2B; if more, we have a big problem ...
            // from another task, or the buffer this task queued for itself
            ParallelComm::Buffer* buffer = NULL;
            MB_CHK_ERR( receive_buffer( jcomm, mtag, sender_proc, size_buffer, buffer ) );
            // now set the tag
            // copy to tag

            for( size_t i = 0; i < tag_handles.size(); i++ )
            {
                rval = mb->tag_set_data( tag_handles[i], ents, (void*)( buffer->buff_ptr ) );
                buffer->buff_ptr += vect_bytes_per_tag[i] * ents.size();
            }
            delete buffer;  // no need for it afterwards
            MB_CHK_ERR( rval );
        }
    }
    else if( graph_type == COVERAGE )  // receive buffer, then extract tag data, in a loop
    {
        // we know that we will need to receive some tag data in a specific order (by ids stored)
        // first, get the ids of the local elements, from owned Range; unpack the buffer in order
        Tag gidTag = mb->globalId_tag();
        std::vector< int > gids;
        gids.resize( owned.size() );
        MB_CHK_ERR( mb->tag_get_data( gidTag, owned, gids.data() ) );
        std::map< int, EntityHandle > gidToHandle;
        size_t i = 0;
        for( Range::iterator it = owned.begin(); it != owned.end(); it++ )
        {
            EntityHandle eh        = *it;
            gidToHandle[gids[i++]] = eh;
        }
        //
        // now, unpack the data and set it to the tag
        for( std::map< int, std::vector< int > >::iterator mit = involved_IDs_map.begin();
             mit != involved_IDs_map.end(); mit++ )
        {
            int sender_proc          = mit->first;
            std::vector< int >& eids = mit->second;
            int size_buffer          = 4 + total_bytes_per_entity *
                                      (int)eids.size();  // hopefully, below 2B; if more, we have a big problem ...
            // from another task, or the buffer this task queued for itself
            ParallelComm::Buffer* buffer = NULL;
            MB_CHK_ERR( receive_buffer( jcomm, mtag, sender_proc, size_buffer, buffer ) );
// start copy
#ifdef VERBOSE
            std::ofstream dbfile;
            std::stringstream outf;
            outf << "recvFrom_" << sender_proc << "_on_proc_" << rankInJoin << ".txt";
            dbfile.open( outf.str().c_str() );
            dbfile << "recvFrom_" << sender_proc << " on proc  " << rankInJoin << "\n";
#endif

            // copy tag data from buffer->buff_ptr
            // data is arranged by tag , and repeat the loop for each entity ()
            // maybe it should be arranged by entity now, not by tag (so one loop for entities,
            // outside)

            for( std::vector< int >::iterator it = eids.begin(); it != eids.end(); ++it )
            {
                int eID                                      = *it;
                std::map< int, EntityHandle >::iterator mit2 = gidToHandle.find( eID );
                if( mit2 == gidToHandle.end() )
                {
                    std::cout << " on rank: " << rankInJoin << " cannot find entity handle with global ID " << eID
                              << "\n";
                    return MB_FAILURE;
                }
                EntityHandle eh = mit2->second;
                for( i = 0; i < tag_handles.size(); i++ )
                {
                    MB_CHK_ERR( mb->tag_set_data( tag_handles[i], &eh, 1, (void*)( buffer->buff_ptr ) ) );
#ifdef VERBOSE
                    dbfile << "global ID " << eID << " local handle " << mb->id_from_handle( eh ) << " vals: ";
                    double* vals = (double*)( buffer->buff_ptr );
                    for( int kk = 0; kk < tag_sizes[i]; kk++ )
                    {
                        dbfile << " " << *vals;
                        vals++;
                    }
                    dbfile << "\n";
#endif
                    buffer->buff_ptr += vect_bytes_per_tag[i];
                }
            }

            // delete receive buffer
            delete buffer;
#ifdef VERBOSE
            dbfile.close();
#endif
        }
    }
    else if( graph_type == DOF_BASED )
    {
        // need to fill up the values for each tag, in the order desired, from the buffer received
        //
        // get all the tags, for all owned entities, and pack the buffers accordingly
        // we do not want to get the tags by entity, it may be too expensive
        std::vector< std::vector< double > > valuesTags;
        valuesTags.resize( tag_handles.size() );
        std::vector< int > perId( tag_handles.size(), 1 );  // doubles per settled id, for each tag
        int bytes_per_id = 0;
        for( size_t i = 0; i < tag_handles.size(); i++ )
        {
            int bytes_per_tag;
            MB_CHK_ERR( mb->tag_get_bytes( tag_handles[i], bytes_per_tag ) );
            valuesTags[i].resize( owned.size() * bytes_per_tag / sizeof( double ) );
            // one double per id for a GLL-node graph, the tag's component count for a cell graph
            // (n_ids_settled is the number of ids this side was settled with)
            if( n_ids_settled > 0 ) perId[i] = std::max< int >( 1, (int)valuesTags[i].size() / n_ids_settled );
            bytes_per_id += perId[i] * (int)sizeof( double );
            // fill the whole array, we will pick up from here
            // we will fill this array, using data from received buffer
            // rval = mb->tag_get_data(owned, (void*)( valuesTags[i].data() ) );MB_CHK_ERR ( rval );
        }
        // now, unpack the data and set the tags
        // Note: prior code did `sendReqs.resize( involved_IDs_map.size() );` here, but
        // receive_tag_values issues no non-blocking sends; the resize populated sendReqs
        // with garbage MPI_Request values that would later trip up MPI_Waitall when the
        // ParCommGraph is reused as a sender. Removed.
        for( std::map< int, std::vector< int > >::iterator mit = involved_IDs_map.begin();
             mit != involved_IDs_map.end(); ++mit )
        {
            int sender_proc                     = mit->first;
            std::vector< int >& eids            = mit->second;
            std::vector< int >& index_in_values = map_index[sender_proc];
            std::vector< int >& index_ptr       = map_ptr[sender_proc];  // this is eids.size()+1;
            int size_buffer                     = 4 + bytes_per_id * (int)eids.size();
            // from another task, or the buffer this task queued for itself
            ParallelComm::Buffer* buffer = NULL;
            MB_CHK_ERR( receive_buffer( jcomm, mtag, sender_proc, size_buffer, buffer ) );
            // use the values in buffer to populate valuesTag arrays, fill it up!
            // an id held by several sender tasks comes from each of them; only the value from the task that
            // holds the canonical copy is used (see accepted_ids_map), whatever order the messages are read in
            std::map< int, std::vector< char > >::iterator ait = accepted_ids_map.find( sender_proc );
            const std::vector< char >* accepted = ( ait != accepted_ids_map.end() ) ? &ait->second : NULL;
            int j = 0;
            for( std::vector< int >::iterator it = eids.begin(); it != eids.end(); ++it, ++j )
            {
                const bool use = ( NULL == accepted || ( *accepted )[j] );
                for( size_t i = 0; i < tag_handles.size(); i++ )
                {
                    // right now, move just doubles; but it could be any type of tag
                    for( int c = 0; c < perId[i]; c++ )
                    {
                        double val = *( (double*)( buffer->buff_ptr ) );
                        buffer->buff_ptr += 8;  // we know we are working with doubles only !!!
                        if( !use ) continue;
                        for( int k = index_ptr[j]; k < index_ptr[j + 1]; k++ )
                            valuesTags[i][(size_t)index_in_values[k] * perId[i] + c] = val;
                    }
                }
            }
            // we are done with the buffer in which we received tags, release / delete it
            delete buffer;
        }
        // now we populated the values for all tags; set now the tags!
        for( size_t i = 0; i < tag_handles.size(); i++ )
        {
            // we will fill this array, using data from received buffer
            MB_CHK_ERR( mb->tag_set_data( tag_handles[i], owned, (void*)( valuesTags[i].data() ) ) );
        }
    }
    return MB_SUCCESS;
}
/*
 * for example
 */
ErrorCode ParCommGraph::settle_send_graph( TupleList& TLcovIDs )
{
    // fill involved_IDs_map with data
    // will have "receiving proc" and global id of element
    int n      = TLcovIDs.get_n();
    graph_type = COVERAGE;  // do not rely only on involved_IDs_map.size(); this can be 0 in some cases
    for( int i = 0; i < n; i++ )
    {
        int to_proc      = TLcovIDs.vi_wr[2 * i];
        int globalIdElem = TLcovIDs.vi_wr[2 * i + 1];
        involved_IDs_map[to_proc].push_back( globalIdElem );
    }
#ifdef VERBOSE
    for( std::map< int, std::vector< int > >::iterator mit = involved_IDs_map.begin(); mit != involved_IDs_map.end();
         ++mit )
    {
        std::cout << " towards task " << mit->first << " send: " << mit->second.size() << " cells " << std::endl;
        for( size_t i = 0; i < mit->second.size(); i++ )
        {
            std::cout << " " << mit->second[i];
        }
        std::cout << std::endl;
    }
#endif
    return MB_SUCCESS;
}

// this will set involved_IDs_map will store all ids to be received from one sender task
void ParCommGraph::SetReceivingAfterCoverage(
    std::map< int, std::set< int > >& idsFromProcs )  // will make sense only on receivers, right now after cov
{
    for( auto mt = idsFromProcs.begin(); mt != idsFromProcs.end(); ++mt )
    {
        int fromProc            = mt->first;
        std::set< int >& setIds = mt->second;
        involved_IDs_map[fromProc].resize( setIds.size() );
        std::vector< int >& listIDs = involved_IDs_map[fromProc];
        size_t indx                 = 0;
        for( std::set< int >::iterator st = setIds.begin(); st != setIds.end(); st++ )
        {
            int valueID     = *st;
            listIDs[indx++] = valueID;
        }
    }
    graph_type = COVERAGE;
    return;
}

void ParCommGraph::settle_comm_by_ids( int comp,
                                       TupleList& TLBackToComp,
                                       std::vector< int >& valuesComp,
                                       const std::vector< int >& positionGids )
{
    // settle comm graph on comp
    if( rootSender || rootReceiver ) std::cout << " settle comm graph by id on component " << comp << "\n";
    int n = TLBackToComp.get_n();
    // third_method = true; // do not rely only on involved_IDs_map.size(); this can be 0 in some
    // cases
    // tuples: (this task, id, other task, 1 if the values of id received from the other task are used)
    std::map< int, std::map< int, char > > uniqueIDs;
    for( int i = 0; i < n; i++ )
    {
        int to_proc                   = TLBackToComp.vi_wr[4 * i + 2];
        int globalId                  = TLBackToComp.vi_wr[4 * i + 1];
        uniqueIDs[to_proc][globalId] = (char)TLBackToComp.vi_wr[4 * i + 3];
    }
    accepted_ids_map.clear();

    // Vector to store element
    // with respective present index
    std::vector< std::pair< int, int > > vp;
    vp.reserve( valuesComp.size() );

    // Inserting element in pair vector
    // to keep track of previous indexes in valuesComp
    for( size_t i = 0; i < valuesComp.size(); ++i )
    {
        vp.push_back( std::make_pair( valuesComp[i], i ) );
    }
    // Sorting pair vector
    sort( vp.begin(), vp.end() );

    // vp[i].first, second

    n_ids_settled = (int)valuesComp.size();

    // count now how many times some value appears in ordered (so in valuesComp)
    for( auto it = uniqueIDs.begin(); it != uniqueIDs.end(); ++it )
    {
        int procId                     = it->first;
        std::map< int, char >& nums    = it->second;
        std::vector< int >& indx       = map_ptr[procId];
        std::vector< int >& indices    = map_index[procId];
        std::vector< char >& accepted  = accepted_ids_map[procId];
        indx.resize( nums.size() + 1 );
        int indexInVp = 0;
        int indexVal  = 0;
        indx[0]       = 0;  // start from 0
        for( auto sst = nums.begin(); sst != nums.end(); ++sst, ++indexVal )
        {
            int val = sst->first;
            involved_IDs_map[procId].push_back( val );
            accepted.push_back( sst->second );
            indx[indexVal + 1] = indx[indexVal];
            while( ( indexInVp < (int)valuesComp.size() ) && ( vp[indexInVp].first <= val ) )  // should be equal !
            {
                if( vp[indexInVp].first == val )
                {
                    indx[indexVal + 1]++;
                    indices.push_back( vp[indexInVp].second );
                }
                indexInVp++;
            }
            // the value sent for this id is the one at the first position: make it the copy of the element
            // with the largest GLOBAL_ID (positions hold the same id in different elements; see
            // iMOAB_ComputeCommGraph), so that it does not depend on the order of the local elements
            if( !positionGids.empty() )
            {
                const int first = indx[indexVal];
                int best        = first;
                for( int k = first + 1; k < indx[indexVal + 1]; k++ )
                    if( positionGids[indices[k]] > positionGids[indices[best]] ) best = k;
                std::swap( indices[first], indices[best] );
            }
        }
    }
#ifdef VERBOSE
    std::stringstream f1;
    std::ofstream dbfile;
    f1 << "Involve_" << comp << "_" << rankInJoin << ".txt";
    dbfile.open( f1.str().c_str() );
    for( auto mit = involved_IDs_map.begin(); mit != involved_IDs_map.end(); ++mit )
    {
        int corrTask                = mit->first;
        std::vector< int >& corrIds = mit->second;
        std::vector< int >& indx    = map_ptr[corrTask];
        std::vector< int >& indices = map_index[corrTask];

        dbfile << " towards proc " << corrTask << " \n";
        for( int i = 0; i < (int)corrIds.size(); i++ )
        {
            dbfile << corrIds[i] << " [" << indx[i] << "," << indx[i + 1] << ")  : ";
            for( int j = indx[i]; j < indx[i + 1]; j++ )
                dbfile << indices[j] << " ";
            dbfile << "\n";
        }
        dbfile << " \n";
    }
    dbfile.close();
#endif

    graph_type = DOF_BASED;
    // now we need to fill back and forth information, needed to fill the arrays
    // for example, from spectral to involved_IDs_map, in case we want to send data from
    // spectral to phys
}
//#undef VERBOSE
// new partition calculation
ErrorCode ParCommGraph::compute_partition( ParallelComm* pco,
                                           Range& owned,
                                           MOAB_PARTITION_METHOD met,
                                           std::vector< char >& zoltanBuffer )
{
    // we are on a task on sender, and need to compute a new partition;
    // primary cells need to be distributed to nb receivers tasks
    // first, we will use graph partitioner, with zoltan;
    // in the graph that we need to build, the first layer of ghosts is needed;
    // can we avoid that ? For example, we can find out from each boundary edge/face what is the
    // other cell (on the other side), then form the global graph, and call zoltan in parallel;
    // the geometric (RCB) methods do not need the adjacency graph, nor any ghost exchange

    // only the Zoltan methods are computed here; the trivial partition uses compute_trivial_partition
    // (and iMOAB_SendMesh falls back to it when MOAB is built without Zoltan)
    if( MOAB_PARTITION_TRIVIAL == met )
        MB_SET_ERR( MB_FAILURE, "compute_partition: use compute_trivial_partition for the trivial partition" );
#ifndef MOAB_HAVE_ZOLTAN
    MB_SET_ERR( MB_FAILURE, "compute_partition: partition method " << (int)met << " requires Zoltan" );
#endif

    Core* mb = (Core*)pco->get_moab();

    double t1, t2, t3;
    t1 = MPI_Wtime();
    // a sender task can own nothing (more component tasks than parts in the file); it still has to take part
    // in the collective calls below (Zoltan, the part to task assignment), so get the dimension from the others
    int localDim   = owned.empty() ? -1 : mb->dimension_from_handle( *owned.rbegin() );
    int primaryDim = -1;
    if( MPI_SUCCESS != MPI_Allreduce( &localDim, &primaryDim, 1, MPI_INT, MPI_MAX, pco->comm() ) ) return MB_FAILURE;
    if( primaryDim < 0 ) MB_SET_ERR( MB_FAILURE, "compute_partition: no entities to send on any sender task" );
    int interfaceDim = primaryDim - 1;  // should be 1 or 2
    Range sharedEdges;

    std::vector< int > shprocs( MAX_SHARING_PROCS );
    std::vector< EntityHandle > shhandles( MAX_SHARING_PROCS );

    Tag gidTag = mb->globalId_tag();
    int np;
    unsigned char pstatus;

    std::multimap< int, int > extraGraphEdges;
    // std::map<int, int> adjCellsId;
    std::map< int, int > extraCellsProc;
    // for the geometric methods, no need to do the exchange for adjacent cells across partition boundary
    // these maps above will be empty for the geometric (RCB) methods
    if( MOAB_PARTITION_ZOLTAN_GRAPH == met )
    {
        MB_CHK_ERR( pco->get_shared_entities( /*int other_proc*/ -1, sharedEdges, interfaceDim,
                                              /*const bool iface*/ true ) );

#ifdef VERBOSE
        std::cout << " on sender task " << pco->rank() << " number of shared interface cells " << sharedEdges.size()
                  << "\n";
#endif
        // find to what processors we need to send the ghost info about the edge
        // first determine the local graph; what elements are adjacent to each cell in owned range
        // cells that are sharing a partition interface edge, are identified first, and form a map
        TupleList TLe;                                     // tuple list for cells
        TLe.initialize( 2, 0, 1, 0, sharedEdges.size() );  // send to, id of adj cell, remote edge
        TLe.enableWriteAccess();

        std::map< EntityHandle, int > edgeToCell;  // from local boundary edge to adjacent cell id
        // will be changed after
        for( Range::iterator eit = sharedEdges.begin(); eit != sharedEdges.end(); eit++ )
        {
            EntityHandle edge = *eit;
            // get the adjacent cell
            Range adjEnts;
            MB_CHK_ERR( mb->get_adjacencies( &edge, 1, primaryDim, false, adjEnts ) );
            if( adjEnts.size() > 0 )
            {
                EntityHandle adjCell = adjEnts[0];
                int gid;
                MB_CHK_ERR( mb->tag_get_data( gidTag, &adjCell, 1, &gid ) );
                MB_CHK_ERR( pco->get_sharing_data( edge, shprocs.data(), shhandles.data(), pstatus, np ) );
                int n                = TLe.get_n();
                TLe.vi_wr[2 * n]     = shprocs[0];
                TLe.vi_wr[2 * n + 1] = gid;
                TLe.vul_wr[n]        = shhandles[0];  // the remote edge corresponding to shared edge
                edgeToCell[edge]     = gid;           // store the map between edge and local id of adj cell
                TLe.inc_n();
            }
        }

#ifdef VERBOSE
        std::stringstream ff2;
        ff2 << "TLe_" << pco->rank() << ".txt";
        TLe.print_to_file( ff2.str().c_str() );
#endif
        // send the data to the other processors:
        ( pco->proc_config().crystal_router() )->gs_transfer( 1, TLe, 0 );
        // on receiver side, each local edge will have the remote cell adjacent to it!

        int ne = TLe.get_n();
        for( int i = 0; i < ne; i++ )
        {
            int sharedProc         = TLe.vi_rd[2 * i];       // this info is coming from here, originally
            int remoteCellID       = TLe.vi_rd[2 * i + 1];   // this is the id of the remote cell, on sharedProc
            EntityHandle localCell = TLe.vul_rd[i];          // this is now local edge/face on this proc
            int localCellId        = edgeToCell[localCell];  // this is the local cell  adjacent to edge/face
            // now, we will need to add to the graph the pair <localCellId, remoteCellID>
            std::pair< int, int > extraAdj = std::make_pair( localCellId, remoteCellID );
            extraGraphEdges.insert( extraAdj );
            // adjCellsId [edgeToCell[localCell]] = remoteCellID;
            extraCellsProc[remoteCellID] = sharedProc;
#ifdef VERBOSE
            std::cout << "local ID " << edgeToCell[localCell] << " remote cell ID: " << remoteCellID << "\n";
#endif
        }
    }
    t2 = MPI_Wtime();
    if( rootSender ) std::cout << " time preparing the input for Zoltan:" << t2 - t1 << " seconds. \n";
    // so adj cells ids; need to call zoltan for parallel partition
#ifdef MOAB_HAVE_ZOLTAN
    {
        // partition in zoltan, either graph or geometric partitioner
        std::unique_ptr< ZoltanPartitioner > mbZTool( new ZoltanPartitioner( mb, pco ) );
        std::map< int, Range > distribution;  // how to distribute owned elements by processors in receiving groups
        // in how many tasks do we want to be distributed?
        int numNewPartitions = (int)receiverTasks.size();
        Range primaryCells   = owned.subset_by_dimension( primaryDim );
        // part index -> index of the receiver task that gets the part
        std::vector< int > partToReceiver;
        const bool restoreCuts = ( MOAB_PARTITION_ZOLTAN_RCB_GNOMONIC_RESTORE_CUTS == met );
        // the stored cuts carry the part to receiver assignment used when they were computed; reuse it, so
        // that the same region goes to the same receiver task for every component
        if( restoreCuts ) MB_CHK_ERR( extract_part_assignment( pco, zoltanBuffer, numNewPartitions, partToReceiver ) );
        MB_CHK_ERR( mbZTool->partition_owned_cells( primaryCells, extraGraphEdges, extraCellsProc, numNewPartitions,
                                                    distribution, met, zoltanBuffer ) );
        if( !restoreCuts ) MB_CHK_ERR( assign_parts_to_receivers( pco, distribution, numNewPartitions, partToReceiver ) );
        // the serialized cuts are on the sender root; store the assignment with them
        if( MOAB_PARTITION_ZOLTAN_RCB_GNOMONIC_STORE_CUTS == met && 0 == pco->rank() )
            append_part_assignment( partToReceiver, zoltanBuffer );
        for( std::map< int, Range >::iterator mit = distribution.begin(); mit != distribution.end(); mit++ )
        {
            int part_index = mit->first;
            if( part_index < 0 || part_index >= numNewPartitions )
                MB_SET_ERR( MB_FAILURE, "compute_partition: part " << part_index << " out of range" );
            split_ranges[receiverTasks[partToReceiver[part_index]]] = mit->second;
        }
    }
#endif
    t3 = MPI_Wtime();
    if( rootSender ) std::cout << " time spent by Zoltan " << t3 - t2 << " seconds. \n";
    return MB_SUCCESS;
}

// Maximum weight assignment of n rows (parts) to n columns (receivers), for sparse positive weights:
// weights[i][j] > 0 for the candidate pairs only. Exact: the Hungarian method with shortest augmenting paths
// (Dijkstra with potentials) on the sparse graph. Every row also has a private "no candidate" column of weight
// 0, so a search always ends at a free column after a few steps, and the work grows with the number of
// candidate pairs, not with n squared. Rows left on their private column get the remaining columns, in
// increasing order. Integer weights, exact arithmetic; the result depends only on the input.
void ParCommGraph::max_weight_assignment( const std::vector< std::map< int, long long > >& weights,
                                          std::vector< int >& rowToCol )
{
    const int n                  = (int)weights.size();
    const long long inf          = std::numeric_limits< long long >::max();
    const int nCols              = 2 * n;  // real columns 0..n-1, private column of row i is n+i
    std::vector< long long > piRow( n, 0 ), piCol( nCols, 0 );
    std::vector< int > matchRow( n, -1 ), matchCol( nCols, -1 );
    // edges of row i, as (column, cost), cost = -weight; the private column has cost 0
    std::vector< std::vector< std::pair< int, long long > > > edges( n );
    for( int i = 0; i < n; i++ )
    {
        for( std::map< int, long long >::const_iterator it = weights[i].begin(); it != weights[i].end(); ++it )
            if( it->second > 0 && it->first >= 0 && it->first < n ) edges[i].push_back( std::make_pair( it->first, -it->second ) );
        edges[i].push_back( std::make_pair( n + i, 0LL ) );
    }

    std::vector< long long > distCol( nCols, inf ), distRow( n, inf );
    std::vector< int > prevRow( nCols, -1 );  // row from which a column was reached
    std::vector< char > done( nCols, 0 );
    std::vector< int > touchedCols, visitedRows;
    typedef std::pair< long long, int > HeapItem;  // (distance, column); ties by column, deterministic
    for( int s = 0; s < n; s++ )
    {
        // potential of the new row, so that the reduced costs of its edges are >= 0
        long long ps = -inf;
        for( size_t e = 0; e < edges[s].size(); e++ )
            ps = std::max( ps, piCol[edges[s][e].first] - edges[s][e].second );
        piRow[s] = ps;

        std::priority_queue< HeapItem, std::vector< HeapItem >, std::greater< HeapItem > > heap;
        distRow[s] = 0;
        visitedRows.push_back( s );
        for( size_t e = 0; e < edges[s].size(); e++ )
        {
            const int j       = edges[s][e].first;
            const long long d = edges[s][e].second + piRow[s] - piCol[j];
            if( d < distCol[j] )
            {
                if( distCol[j] == inf ) touchedCols.push_back( j );
                distCol[j] = d;
                prevRow[j] = s;
                heap.push( HeapItem( d, j ) );
            }
        }
        int end          = -1;
        long long dEnd   = 0;
        std::vector< int > finalized;
        while( !heap.empty() )
        {
            const HeapItem top = heap.top();
            heap.pop();
            const int j = top.second;
            if( done[j] || top.first != distCol[j] ) continue;
            done[j] = 1;
            finalized.push_back( j );
            if( matchCol[j] < 0 )
            {
                end  = j;
                dEnd = top.first;
                break;
            }
            const int r = matchCol[j];  // continue the alternating path through the row matched to j
            distRow[r]  = top.first;
            visitedRows.push_back( r );
            for( size_t e = 0; e < edges[r].size(); e++ )
            {
                const int k = edges[r][e].first;
                if( done[k] ) continue;
                const long long d = top.first + edges[r][e].second + piRow[r] - piCol[k];
                if( d < distCol[k] )
                {
                    if( distCol[k] == inf ) touchedCols.push_back( k );
                    distCol[k] = d;
                    prevRow[k] = r;
                    heap.push( HeapItem( d, k ) );
                }
            }
        }
        // the private column of row s is free, so a path always exists
        assert( end >= 0 );
        // potentials: lower those of the nodes reached before the end by (dEnd - distance); reduced costs stay
        // >= 0, and are 0 on the shortest path
        for( size_t f = 0; f < finalized.size(); f++ )
            piCol[finalized[f]] -= dEnd - distCol[finalized[f]];
        for( size_t v = 0; v < visitedRows.size(); v++ )
            piRow[visitedRows[v]] -= dEnd - distRow[visitedRows[v]];
        // augment along the path, from the free column back to row s
        int col = end;
        while( true )
        {
            const int r        = prevRow[col];
            const int previous = matchRow[r];
            matchRow[r]        = col;
            matchCol[col]      = r;
            if( r == s ) break;
            col = previous;
        }
        // reset the search arrays that were touched
        for( size_t t = 0; t < touchedCols.size(); t++ )
        {
            distCol[touchedCols[t]] = inf;
            prevRow[touchedCols[t]] = -1;
            done[touchedCols[t]]    = 0;
        }
        for( size_t v = 0; v < visitedRows.size(); v++ )
            distRow[visitedRows[v]] = inf;
        touchedCols.clear();
        visitedRows.clear();
    }

    // rows on their private column take the free real columns, in increasing order
    rowToCol.assign( n, -1 );
    std::vector< char > used( n, 0 );
    for( int i = 0; i < n; i++ )
        if( matchRow[i] < n )
        {
            rowToCol[i]         = matchRow[i];
            used[matchRow[i]] = 1;
        }
    int next = 0;
    for( int i = 0; i < n; i++ )
    {
        if( rowToCol[i] >= 0 ) continue;
        while( used[next] )
            next++;
        rowToCol[i] = next;
        used[next]  = 1;
    }
}

// The part numbers of a Zoltan partition say nothing about where the cells are now; part p used to go to
// receiver p. When sender and receiver groups share tasks, choose the receiver of each part so that as many
// cells as possible stay on their task: the weight of (part p, receiver k) is the number of cells of part p
// owned by the sender task that is also receiver k, and the assignment is a maximum weight one (exact, see
// max_weight_assignment). Among the best assignments, the one that keeps the most parts on receiver p (as
// before) is chosen, so without common tasks this is the identity. The parts themselves, hence the load
// balance, do not change. Computed on the sender root, broadcast; collective on the sender group.
ErrorCode ParCommGraph::assign_parts_to_receivers( ParallelComm* pco,
                                                   const std::map< int, Range >& distribution,
                                                   int numParts,
                                                   std::vector< int >& partToReceiver )
{
    // local (part, number of cells) pairs, gathered on the sender root
    std::vector< int > localPairs;
    for( std::map< int, Range >::const_iterator mit = distribution.begin(); mit != distribution.end(); ++mit )
    {
        localPairs.push_back( mit->first );
        localPairs.push_back( (int)mit->second.size() );
    }
    const int nSenders = (int)senderTasks.size();
    const bool root    = ( 0 == pco->rank() );
    int nLocal         = (int)localPairs.size();
    std::vector< int > counts( root ? nSenders : 1 ), displs( root ? nSenders + 1 : 1, 0 );
    if( MPI_SUCCESS != MPI_Gather( &nLocal, 1, MPI_INT, counts.data(), 1, MPI_INT, 0, pco->comm() ) )
        return MB_FAILURE;
    if( root )
        for( int s = 0; s < nSenders; s++ )
            displs[s + 1] = displs[s] + counts[s];
    std::vector< int > allPairs( root ? displs[nSenders] : 0 );
    if( MPI_SUCCESS != MPI_Gatherv( localPairs.data(), nLocal, MPI_INT, allPairs.data(), counts.data(),
                                    displs.data(), MPI_INT, 0, pco->comm() ) )
        return MB_FAILURE;

    partToReceiver.assign( numParts, -1 );
    if( root )
    {
        std::map< int, int > receiverIndex;  // task in the joint communicator -> index in the receiver group
        for( int k = 0; k < (int)receiverTasks.size(); k++ )
            receiverIndex[receiverTasks[k]] = k;
        // weight of (part, receiver): cells of the part on the sender task that is also that receiver, scaled
        // by numParts + 1, plus 1 if receiver == part; a maximum weight assignment keeps the most cells on their
        // task, and among those the most parts on the receiver they had before (part p to receiver p)
        const long long scale = (long long)numParts + 1;
        std::vector< std::map< int, long long > > weights( numParts );
        for( int s = 0; s < nSenders; s++ )
        {
            std::map< int, int >::iterator rit = receiverIndex.find( senderTasks[s] );
            if( rit == receiverIndex.end() || rit->second >= numParts ) continue;
            for( int i = displs[s]; i < displs[s + 1]; i += 2 )
            {
                const int part = allPairs[i];
                if( part < 0 || part >= numParts || allPairs[i + 1] <= 0 ) continue;
                weights[part][rit->second] += scale * allPairs[i + 1];
            }
        }
        for( int part = 0; part < numParts; part++ )
            weights[part][part] += 1;
        max_weight_assignment( weights, partToReceiver );
    }
    if( MPI_SUCCESS != MPI_Bcast( partToReceiver.data(), numParts, MPI_INT, 0, pco->comm() ) ) return MB_FAILURE;
    return MB_SUCCESS;
}

// The part to receiver assignment travels with the serialized RCB cuts, as a trailer:
// [serialized cuts][int assignment[n]][int n][8 byte marker]. Buffers stored without it restore with the
// identity assignment.
static const char partAssignmentMarker[8] = { 'M', 'B', 'P', 'A', 'R', 'T', 'S', '1' };

void ParCommGraph::append_part_assignment( const std::vector< int >& partToReceiver, std::vector< char >& zoltanBuffer )
{
    const int n          = (int)partToReceiver.size();
    const size_t oldSize = zoltanBuffer.size();
    zoltanBuffer.resize( oldSize + ( n + 1 ) * sizeof( int ) + sizeof( partAssignmentMarker ) );
    char* p = zoltanBuffer.data() + oldSize;
    if( n > 0 ) std::memcpy( p, partToReceiver.data(), n * sizeof( int ) );
    p += n * sizeof( int );
    std::memcpy( p, &n, sizeof( int ) );
    p += sizeof( int );
    std::memcpy( p, partAssignmentMarker, sizeof( partAssignmentMarker ) );
}

// on the sender root, strip the assignment from the stored cuts; broadcast it to the sender group (collective)
ErrorCode ParCommGraph::extract_part_assignment( ParallelComm* pco,
                                                 std::vector< char >& zoltanBuffer,
                                                 int numParts,
                                                 std::vector< int >& partToReceiver )
{
    // status: 1 the assignment was stored, 0 none (identity), -1 stored for a different number of parts
    int status = 0;
    partToReceiver.resize( numParts );
    for( int part = 0; part < numParts; part++ )
        partToReceiver[part] = part;
    if( 0 == pco->rank() )
    {
        const size_t markerSize = sizeof( partAssignmentMarker );
        const size_t size       = zoltanBuffer.size();
        if( size >= markerSize + sizeof( int ) &&
            0 == std::memcmp( zoltanBuffer.data() + size - markerSize, partAssignmentMarker, markerSize ) )
        {
            int n = -1;
            std::memcpy( &n, zoltanBuffer.data() + size - markerSize - sizeof( int ), sizeof( int ) );
            const size_t trailer = ( n >= 0 ) ? markerSize + ( n + 1 ) * sizeof( int ) : size + 1;
            if( n != numParts || trailer > size )
                status = -1;
            else
            {
                std::memcpy( partToReceiver.data(), zoltanBuffer.data() + size - trailer, n * sizeof( int ) );
                zoltanBuffer.resize( size - trailer );
                status = 1;
            }
        }
    }
    if( MPI_SUCCESS != MPI_Bcast( &status, 1, MPI_INT, 0, pco->comm() ) ) return MB_FAILURE;
    if( status < 0 )
        MB_SET_ERR( MB_FAILURE, "the stored RCB cuts were computed for a different number of receiver tasks" );
    if( 1 == status && MPI_SUCCESS != MPI_Bcast( partToReceiver.data(), numParts, MPI_INT, 0, pco->comm() ) )
        return MB_FAILURE;
    return MB_SUCCESS;
}

// at this moment, each sender task has split_ranges formed;
// we need to aggregate that info and send it to receiver
ErrorCode ParCommGraph::send_graph_partition( ParallelComm* pco, MPI_Comm jcomm, std::vector< char >& zoltanBuffer )
{
    // first, accumulate the info to root of sender; use gatherv
    // first, accumulate number of receivers from each sender, to the root receiver
    int numberReceivers =
        (int)split_ranges.size();            // these are ranges of elements to be sent to each receiver, from this task
    int nSenders = (int)senderTasks.size();  //
    // this sender will have to send to this many receivers
    std::vector< int > displs( 1 );  // displacements for gatherv
    std::vector< int > counts( 1 );
    if( is_root_sender() )
    {
        displs.resize( nSenders + 1 );
        counts.resize( nSenders );
    }

    int ierr = MPI_Gather( &numberReceivers, 1, MPI_INT, counts.data(), 1, MPI_INT, 0, pco->comm() );
    if( ierr != MPI_SUCCESS ) return MB_FAILURE;
    // compute now displacements
    if( is_root_sender() )
    {
        displs[0] = 0;
        for( int k = 0; k < nSenders; k++ )
        {
            displs[k + 1] = displs[k] + counts[k];
        }
    }
    std::vector< int > buffer;
    if( is_root_sender() ) buffer.resize( displs[nSenders] );  // the last one will have the total count now

    std::vector< int > recvs;
    for( std::map< int, Range >::iterator mit = split_ranges.begin(); mit != split_ranges.end(); mit++ )
    {
        recvs.push_back( mit->first );
    }
    ierr = MPI_Gatherv( recvs.data(), numberReceivers, MPI_INT, buffer.data(), counts.data(), displs.data(), MPI_INT, 0,
                        pco->comm() );
    if( ierr != MPI_SUCCESS ) return MB_FAILURE;

    // now form recv_graph map; points from the
    // now form the graph to be sent to the other side; only on root
    if( is_root_sender() )
    {
#ifdef GRAPH_INFO
        std::ofstream dbfileSender;
        std::stringstream outf;
        outf << "S_" << compid1 << "_R_" << compid2 << "_SenderGraph.txt";
        dbfileSender.open( outf.str().c_str() );
        dbfileSender << " number senders: " << nSenders << "\n";
        dbfileSender << " senderRank \treceivers \n";
        for( int k = 0; k < nSenders; k++ )
        {
            int indexInBuff = displs[k];
            int senderTask  = senderTasks[k];
            dbfileSender << senderTask << "\t\t";
            for( int j = 0; j < counts[k]; j++ )
            {
                int recvTask = buffer[indexInBuff + j];
                dbfileSender << recvTask << " ";
            }
            dbfileSender << "\n";
        }
        dbfileSender.close();
#endif
        for( int k = 0; k < nSenders; k++ )
        {
            int indexInBuff = displs[k];
            int senderTask  = senderTasks[k];
            for( int j = 0; j < counts[k]; j++ )
            {
                int recvTask = buffer[indexInBuff + j];
                recv_graph[recvTask].push_back( senderTask );  // this will be packed and sent to root receiver, with
                                                               // nonblocking send
            }
        }
#ifdef GRAPH_INFO
        std::ofstream dbfile;
        std::stringstream outf2;
        outf2 << "S_" << compid1 << "_R_" << compid2 << "_RecvGraph.txt";
        dbfile.open( outf2.str().c_str() );
        dbfile << " number receivers: " << recv_graph.size() << "\n";
        dbfile << " receiverRank \tsenders \n";
        for( std::map< int, std::vector< int > >::iterator mit = recv_graph.begin(); mit != recv_graph.end(); mit++ )
        {
            int recvTask                = mit->first;
            std::vector< int >& senders = mit->second;
            dbfile << recvTask << "\t\t";
            for( std::vector< int >::iterator vit = senders.begin(); vit != senders.end(); vit++ )
                dbfile << *vit << " ";
            dbfile << "\n";
        }
        dbfile.close();
#endif
        // this is the same as trivial partition
        MB_CHK_ERR( send_graph( jcomm, zoltanBuffer ) );
    }

    return MB_SUCCESS;
}
// method to expose local graph info: sender id, receiver id, sizes of elements to send, after or
// before intersection
ErrorCode ParCommGraph::dump_comm_information( const std::string& prefix, int is_send, int verbose )
{
    //
    if( -1 != rankInGroup1 && 1 == is_send )  // it is a sender task
    {
        std::ofstream dbfile;
        std::stringstream outf;
        outf << prefix << "_sender_" << rankInGroup1 << "_joint" << rankInJoin << "_type_" << (int)graph_type << ".txt";
        dbfile.open( outf.str().c_str() );

        if( graph_type == COVERAGE )
        {
            for( std::map< int, std::vector< int > >::iterator mit = involved_IDs_map.begin();
                 mit != involved_IDs_map.end(); mit++ )
            {
                int receiver_proc        = mit->first;
                std::vector< int >& eids = mit->second;
                dbfile << "receiver: " << receiver_proc << " size:" << eids.size() << "\n";
                if( verbose >= 1 )
                {
                    for( size_t i = 0; i < eids.size(); i++ )
                    {
                        dbfile << eids[i] << " ";
                        if( i % 20 == 19 ) dbfile << "\n";
                    }
                    dbfile << "\n";
                }
            }
        }
        else if( graph_type == INITIAL_MIGRATE )  // just after migration
        {
            for( std::map< int, Range >::iterator mit = split_ranges.begin(); mit != split_ranges.end(); mit++ )
            {
                int receiver_proc = mit->first;
                Range& eids       = mit->second;
                dbfile << "receiver: " << receiver_proc << " size:" << eids.size() << "\n";
            }
        }
        else if( graph_type == DOF_BASED )  // just after migration, or from computeGraph
        {
            for( std::map< int, std::vector< int > >::iterator mit = involved_IDs_map.begin();
                 mit != involved_IDs_map.end(); mit++ )
            {
                int receiver_proc = mit->first;
                dbfile << "receiver: " << receiver_proc << " size:" << mit->second.size() << "\n";
            }
        }
        dbfile.close();
    }
    if( -1 != rankInGroup2 && 0 == is_send )  // it is a receiver task
    {
        std::ofstream dbfile;
        std::stringstream outf;
        outf << prefix << "_receiver_" << rankInGroup2 << "_joint" << rankInJoin << "_type_" << (int)graph_type
             << ".txt";
        dbfile.open( outf.str().c_str() );

        if( graph_type == COVERAGE )
        {
            for( std::map< int, std::vector< int > >::iterator mit = involved_IDs_map.begin();
                 mit != involved_IDs_map.end(); mit++ )
            {
                int sender_proc          = mit->first;
                std::vector< int >& eids = mit->second;
                dbfile << "sender: " << sender_proc << " size:" << eids.size() << "\n";
                if( verbose >= 1 )
                {
                    for( size_t i = 0; i < eids.size(); i++ )
                    {
                        dbfile << eids[i] << " ";
                        if( i % 20 == 19 ) dbfile << "\n";
                    }
                    dbfile << "\n";
                }
            }
        }
        else if( graph_type == INITIAL_MIGRATE )  // just after migration
        {
            for( std::map< int, Range >::iterator mit = split_ranges.begin(); mit != split_ranges.end(); mit++ )
            {
                int sender_proc = mit->first;
                Range& eids     = mit->second;
                dbfile << "sender: " << sender_proc << " size:" << eids.size() << "\n";
            }
        }
        else if( graph_type == DOF_BASED )  // just after migration
        {
            for( std::map< int, std::vector< int > >::iterator mit = involved_IDs_map.begin();
                 mit != involved_IDs_map.end(); mit++ )
            {
                int sender_proc = mit->first;
                dbfile << "receiver: " << sender_proc << " size:" << mit->second.size() << "\n";
            }
        }
        dbfile.close();
    }
    return MB_SUCCESS;
}
}  // namespace moab
