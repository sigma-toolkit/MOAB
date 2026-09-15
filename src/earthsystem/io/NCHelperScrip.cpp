/*
 * NCHelperScrip.cpp
 */

#include "NCHelperScrip.hpp"
#include "moab/ReadUtilIface.hpp"
#include "AEntityFactory.hpp"
#include "moab/earthsystem/intx_mesh/IntxUtils.hpp"
#ifdef MOAB_HAVE_MPI
#include "moab/ParallelMergeMesh.hpp"
#endif
#ifdef MOAB_HAVE_ZOLTAN
#include "moab/ZoltanPartitioner.hpp"
#endif

namespace moab
{

bool NCHelperScrip::can_read_file( ReadNC* readNC, int /*fileId*/ )
{
    std::vector< std::string >& dimNames = readNC->dimNames;

    // If dimension names "grid_size" AND "grid_corners" AND "grid_rank" exist then it should be the Scrip grid
    if( ( std::find( dimNames.begin(), dimNames.end(), std::string( "grid_size" ) ) != dimNames.end() ) &&
        ( std::find( dimNames.begin(), dimNames.end(), std::string( "grid_corners" ) ) != dimNames.end() ) &&
        ( std::find( dimNames.begin(), dimNames.end(), std::string( "grid_rank" ) ) != dimNames.end() ) )
    {
        return true;
    }

    return false;
}
ErrorCode NCHelperScrip::init_mesh_vals()
{
    Interface*& mbImpl                   = _readNC->mbImpl;
    std::vector< std::string >& dimNames = _readNC->dimNames;
    std::vector< int >& dimLens          = _readNC->dimLens;

    unsigned int idx;
    std::vector< std::string >::iterator vit;

    // get grid_size
    if( ( vit = std::find( dimNames.begin(), dimNames.end(), "grid_size" ) ) != dimNames.end() )
    {
        idx       = vit - dimNames.begin();
        grid_size = dimLens[idx];
    }

    // get grid_corners
    if( ( vit = std::find( dimNames.begin(), dimNames.end(), "grid_corners" ) ) != dimNames.end() )
    {
        idx          = vit - dimNames.begin();
        grid_corners = dimLens[idx];
    }

    // get grid_rank
    if( ( vit = std::find( dimNames.begin(), dimNames.end(), "grid_rank" ) ) != dimNames.end() )
    {
        idx       = vit - dimNames.begin();
        grid_rank = dimLens[idx];
    }

    // do not need conventional tags
    Tag convTagsCreated = 0;
    int def_val         = 0;
    MB_CHK_SET_ERR( mbImpl->tag_get_handle( "__CONV_TAGS_CREATED", 1, MB_TYPE_INTEGER, convTagsCreated,
                                            MB_TAG_SPARSE | MB_TAG_CREAT, &def_val ),
                    "Trouble getting _CONV_TAGS_CREATED tag" );
    int create_conv_tags_flag = 1;
    MB_CHK_SET_ERR( mbImpl->tag_set_data( convTagsCreated, &_fileSet, 1, &create_conv_tags_flag ),
                    "Trouble setting _CONV_TAGS_CREATED tag" );

    // decide now the units, by looking at grid_center_lon
    int xCellVarId;
    int success = NCFUNC( inq_varid )( _fileId, "grid_center_lon", &xCellVarId );
    if( success ) MB_CHK_SET_ERR( MB_FAILURE, "Trouble getting grid_center_lon" );
    std::map< std::string, ReadNC::VarData >& varInfo = _readNC->varInfo;
    auto vmit                                         = varInfo.find( "grid_center_lon" );
    if( varInfo.end() == vmit ) MB_SET_ERR( MB_FAILURE, "Couldn't find variable " << "grid_center_lon" );
    ReadNC::VarData& glData = vmit->second;
    auto attIt              = glData.varAtts.find( "units" );
    if( attIt != glData.varAtts.end() )
    {
        unsigned int sz = attIt->second.attLen;
        std::string att_data;
        att_data.resize( sz + 1 );
        att_data[sz] = '\000';
        success =
            NCFUNC( get_att_text )( _fileId, attIt->second.attVarId, attIt->second.attName.c_str(), &att_data[0] );
        if( 0 == success && att_data.find( "radians" ) != std::string::npos ) degrees = false;
    }

    return MB_SUCCESS;
}
ErrorCode NCHelperScrip::assign_local_vertex_global_ids( Range& verts )
{
    Interface*& mbImpl = _readNC->mbImpl;
    if( verts.empty() ) return MB_SUCCESS;

    Tag gidTag = mbImpl->globalId_tag();
    std::vector< int > gids( verts.size() );
    int id = 1;
    for( size_t i = 0; i < gids.size(); i++ )
        gids[i] = id++;
    MB_CHK_SET_ERR( mbImpl->tag_set_data( gidTag, verts, &gids[0] ),
                    "Failed to assign GLOBAL_ID to SCRIP vertices" );
    return MB_SUCCESS;
}

ErrorCode NCHelperScrip::create_mesh( Range& faces )
{
    Interface*& mbImpl  = _readNC->mbImpl;
    DebugOutput& dbgOut = _readNC->dbgOut;
    Tag& mGlobalIdTag   = _readNC->mGlobalIdTag;
    ErrorCode rval;

#ifdef MOAB_HAVE_MPI
    int rank              = 0;
    int procs             = 1;
    bool& isParallel      = _readNC->isParallel;
    ParallelComm* myPcomm = NULL;
    if( isParallel )
    {
        myPcomm = _readNC->myPcomm;
        rank    = myPcomm->proc_config().proc_rank();
        procs   = myPcomm->proc_config().proc_size();
    }

    if( procs >= 2 )
    {
        // Shift rank to obtain a rotated trivial partition
        int shifted_rank           = rank;
        int& trivialPartitionShift = _readNC->trivialPartitionShift;
        if( trivialPartitionShift > 0 ) shifted_rank = ( rank + trivialPartitionShift ) % procs;

        // Compute the number of local cells on this proc
        nLocalCells = int( std::floor( 1.0 * grid_size / procs ) );

        // The starting global cell index in the MPAS file for this proc
        int start_cell_idx = shifted_rank * nLocalCells;

        // Number of extra cells after equal split over procs
        int iextra = grid_size % procs;

        // Allocate extra cells over procs
        if( shifted_rank < iextra ) nLocalCells++;
        start_cell_idx += std::min( shifted_rank, iextra );

        start_cell_idx++;  // 0 based -> 1 based

        // Redistribute local cells after trivial partition (e.g. apply Zoltan partition)
        MB_CHK_SET_ERR( redistribute_local_cells( start_cell_idx, myPcomm ),
                        "Failed to redistribute local cells after trivial partition" );
    }
    else
    {
        nLocalCells = grid_size;
        localGidCells.insert( 1, nLocalCells );
    }
#else
    nLocalCells = grid_size;
    localGidCells.insert( 1, nLocalCells );
#endif
    dbgOut.tprintf( 1, " localGidCells.psize() = %d\n", (int)localGidCells.psize() );
    dbgOut.tprintf( 1, " localGidCells.size() = %d\n", (int)localGidCells.size() );

    // double grid_corner_lat(grid_size, grid_corners) ;
    // double grid_corner_lon(grid_size, grid_corners) ;
    int xvId, yvId;
    int success = NCFUNC( inq_varid )( _fileId, "grid_corner_lon", &xvId );
    if( success ) MB_SET_ERR( MB_FAILURE, "Failed to get variable id of grid_corner_lon" );
    success = NCFUNC( inq_varid )( _fileId, "grid_corner_lat", &yvId );
    if( success ) MB_SET_ERR( MB_FAILURE, "Failed to get variable id of grid_corner_lat" );

    // important upgrade: read masks if they exist, and save them as tags
    int gmId      = -1;
    int sizeMasks = 0;
#ifdef MOAB_HAVE_PNETCDF
    int factorRequests = 4;  // we would read in general 4 variables, xv, yv, xc and yc
#endif
    success     = NCFUNC( inq_varid )( _fileId, "grid_imask", &gmId );
    Tag maskTag = 0;  // not sure yet if we have the masks or not
    if( success )
    {
        gmId = -1;  // we do not have masks
    }
    else
    {
        sizeMasks = nLocalCells;
#ifdef MOAB_HAVE_PNETCDF
        factorRequests = 5;  // we also need to read masks distributed
#endif
        // create the maskTag GRID_IMASK, with default value of 1
        int def_val = 1;
        MB_CHK_SET_ERR( mbImpl->tag_get_handle( "GRID_IMASK", 1, MB_TYPE_INTEGER, maskTag, MB_TAG_DENSE | MB_TAG_CREAT,
                                                &def_val ),
                        "Trouble creating GRID_IMASK tag" );
    }

    // The cell centres are kept as GRID_CENTER_LON / GRID_CENTER_LAT tags, in degrees. They are not
    // a function of the corners (a SCRIP centre is whatever the grid generator chose), so a mesh
    // converted to h5m would otherwise lose them, and a map computed from it would carry corner
    // means as its xc/yc instead of the values a map computed from this file carries.
    int xcId, ycId;
    success = NCFUNC( inq_varid )( _fileId, "grid_center_lon", &xcId );
    if( success ) MB_SET_ERR( MB_FAILURE, "Failed to get variable id of grid_center_lon" );
    success = NCFUNC( inq_varid )( _fileId, "grid_center_lat", &ycId );
    if( success ) MB_SET_ERR( MB_FAILURE, "Failed to get variable id of grid_center_lat" );
    // degrees unless the variable's units start with "radian", the rule the map writer applies
    auto inRadians = [this]( const char* name ) {
        auto vit = _readNC->varInfo.find( name );
        if( vit == _readNC->varInfo.end() ) return false;
        auto ait = vit->second.varAtts.find( "units" );
        if( ait == vit->second.varAtts.end() || ait->second.attLen == 0 ) return false;
        std::string units( ait->second.attLen, '\0' );
        if( NCFUNC( get_att_text )( _fileId, ait->second.attVarId, ait->second.attName.c_str(), &units[0] ) )
            return false;
        return units.compare( 0, 6, "radian" ) == 0;
    };
    const bool centreRadians[2] = { inRadians( "grid_center_lon" ), inRadians( "grid_center_lat" ) };
    Tag xcTag, ycTag;
    MB_CHK_SET_ERR( mbImpl->tag_get_handle( "GRID_CENTER_LON", 1, MB_TYPE_DOUBLE, xcTag, MB_TAG_DENSE | MB_TAG_CREAT ),
                    "Trouble creating GRID_CENTER_LON tag" );
    MB_CHK_SET_ERR( mbImpl->tag_get_handle( "GRID_CENTER_LAT", 1, MB_TYPE_DOUBLE, ycTag, MB_TAG_DENSE | MB_TAG_CREAT ),
                    "Trouble creating GRID_CENTER_LAT tag" );

    std::vector< double > xv( nLocalCells * grid_corners );
    std::vector< double > yv( nLocalCells * grid_corners );
    std::vector< double > xc( nLocalCells ), yc( nLocalCells );
    std::vector< int > masks( sizeMasks );
#ifdef MOAB_HAVE_PNETCDF
    size_t nb_reads = localGidCells.psize();
    std::vector< int > requests( nb_reads * factorRequests );
    std::vector< int > statuss( nb_reads * factorRequests );
    size_t idxReq = 0;
#endif
    size_t indexInArray     = 0;
    size_t indexInMaskArray = 0;
    size_t indexInCellArray = 0;
    for( Range::pair_iterator pair_iter = localGidCells.pair_begin(); pair_iter != localGidCells.pair_end();
         ++pair_iter )
    {
        EntityHandle starth      = pair_iter->first;
        EntityHandle endh        = pair_iter->second;
        NCDF_SIZE read_starts[2] = { static_cast< NCDF_SIZE >( starth - 1 ), 0 };
        NCDF_SIZE read_counts[2] = { static_cast< NCDF_SIZE >( endh - starth + 1 ),
                                     static_cast< NCDF_SIZE >( grid_corners ) };

        // Do a partial read in each subrange
#ifdef MOAB_HAVE_PNETCDF
        success = NCFUNCREQG( _vara_double )( _fileId, xvId, read_starts, read_counts, &( xv[indexInArray] ),
                                              &requests[idxReq++] );
#else
        success = NCFUNCAG( _vara_double )( _fileId, xvId, read_starts, read_counts, &( xv[indexInArray] ) );
#endif
        if( success ) MB_SET_ERR( MB_FAILURE, "Failed to read grid_corner_lon data in a loop" );

        // Do a partial read in each subrange
#ifdef MOAB_HAVE_PNETCDF
        success = NCFUNCREQG( _vara_double )( _fileId, yvId, read_starts, read_counts, &( yv[indexInArray] ),
                                              &requests[idxReq++] );
#else
        success = NCFUNCAG( _vara_double )( _fileId, yvId, read_starts, read_counts, &( yv[indexInArray] ) );
#endif
        if( success ) MB_SET_ERR( MB_FAILURE, "Failed to read grid_corner_lat data in a loop" );
        // Increment the index for next subrange
        indexInArray += ( endh - starth + 1 ) * grid_corners;

        NCDF_SIZE read_st = static_cast< NCDF_SIZE >( starth - 1 );
        NCDF_SIZE read_ct = static_cast< NCDF_SIZE >( endh - starth + 1 );
#ifdef MOAB_HAVE_PNETCDF
        success = NCFUNCREQG( _vara_double )( _fileId, xcId, &read_st, &read_ct, &( xc[indexInCellArray] ),
                                              &requests[idxReq++] );
        if( !success )
            success = NCFUNCREQG( _vara_double )( _fileId, ycId, &read_st, &read_ct, &( yc[indexInCellArray] ),
                                                  &requests[idxReq++] );
#else
        success = NCFUNCAG( _vara_double )( _fileId, xcId, &read_st, &read_ct, &( xc[indexInCellArray] ) );
        if( !success ) success = NCFUNCAG( _vara_double )( _fileId, ycId, &read_st, &read_ct, &( yc[indexInCellArray] ) );
#endif
        if( success ) MB_SET_ERR( MB_FAILURE, "Failed to read grid_center_lon/lat data in a loop" );
        indexInCellArray += endh - starth + 1;

        if( gmId >= 0 )  // it means we need to read masks too, distributed:
        {
            // Do a partial read in each subrange, for mask variable:
#ifdef MOAB_HAVE_PNETCDF
            success = NCFUNCREQG( _vara_int )( _fileId, gmId, &read_st, &read_ct, &( masks[indexInMaskArray] ),
                                               &requests[idxReq++] );
#else
            success = NCFUNCAG( _vara_int )( _fileId, gmId, &read_st, &read_ct, &( masks[indexInMaskArray] ) );
#endif
            if( success ) MB_SET_ERR( MB_FAILURE, "Failed on mask read " );
            indexInMaskArray += endh - starth + 1;
        }
    }

#ifdef MOAB_HAVE_PNETCDF
    // Wait outside the loop
    success = NCFUNC( wait_all )( _fileId, requests.size(), &requests[0], &statuss[0] );
    if( success ) MB_SET_ERR( MB_FAILURE, "Failed on wait_all" );
#endif

    // int grid_dims(grid_rank)
    {
        int gdId;
        int success = NCFUNC( inq_varid )( _fileId, "grid_dims", &gdId );
        if( success ) MB_SET_ERR( MB_FAILURE, "Failed to get variable id of grid_dims" );

        // If rectilinear attribute present, mark it
        std::vector< int > vecDimSizes( 3, 0 );
        Tag rectilinearTag;
        // Tag data contains: guessed mesh type,     mesh size1,     mesh size 2
        //          Example:  CS(0)/ICO(1)/ICOD(2),  num_elements,   num_nodes
        //                 :       RLL(3),           num_lat,        num_lon

        // create the maskTag GRID_IMASK, with default value of 1

        vecDimSizes[0] = ( grid_rank == 2 ? 1 /* moab::TempestRemapper::RLL */ : 0 /* moab::TempestRemapper::CS */ );
        vecDimSizes[1] = grid_size;  // number of elements
        vecDimSizes[2] = grid_size;  // number of elements
        // Deliberately created without a default value. It used to default to vecDimSizes,
        // which made every entity that had never been tagged -- the root set, and the file set
        // of any mesh loaded afterwards -- answer with *this* file's numbers. Reading a SCRIP
        // grid and then an unstructured h5m mesh into one instance therefore left the h5m mesh
        // looking like a rank-2 structured grid, and the map written from the pair claimed
        // rank 2 on both sides. With no default an untagged set reports MB_TAG_NOT_FOUND,
        // which is the honest answer and what TempestRemapper::LoadNativeMesh now relies on.
        rval = mbImpl->tag_get_handle( "ClimateMetadata", 3, MB_TYPE_INTEGER, rectilinearTag,
                                       MB_TAG_SPARSE | MB_TAG_CREAT );
        if( MB_ALREADY_ALLOCATED != rval && MB_SUCCESS != rval )
            MB_CHK_SET_ERR( rval, "can't create rectilinear sizes tag" );

        if( grid_rank == 2 )
        {
            NCDF_SIZE read_starts[1] = { static_cast< NCDF_SIZE >( 0 ) };
            NCDF_SIZE read_counts[1] = { static_cast< NCDF_SIZE >( grid_rank ) };

            // Do a partial read in each subrange
#ifdef MOAB_HAVE_PNETCDF
            std::vector< int > requeststatus( 2 );
            success = NCFUNCREQG( _vara_int )( _fileId, gdId, read_starts, read_counts, vecDimSizes.data() + 1,
                                               &requeststatus[0] );
            if( success ) MB_SET_ERR( MB_FAILURE, "Failed to read grid_dims data" );

            // Wait outside the loop
            success = NCFUNC( wait_all )( _fileId, 1, &requeststatus[0], &requeststatus[1] );
            if( success ) MB_SET_ERR( MB_FAILURE, "Failed on wait_all" );
#else
            success = NCFUNCAG( _vara_int )( _fileId, gdId, read_starts, read_counts, vecDimSizes.data() + 1 );
            if( success ) MB_SET_ERR( MB_FAILURE, "Failed to read grid_dims data" );
#endif
        }

        rval = mbImpl->tag_set_data( rectilinearTag, &_fileSet, 1, vecDimSizes.data() );
    }

    // so we read xv, yv for all corners in the local mesh, and masks if they exist

    // Create vertices; first identify different ones, with a tolerance
    std::map< Node3D, EntityHandle > vertex_map;

    // Set vertex coordinates
    // will read all xv, yv, but use only those with correct mask on

    int elem_index = 0;   // local index in netcdf arrays
    double pideg   = 1.;  // radians
    if( degrees ) pideg = acos( -1.0 ) / 180.0;

    for( ; elem_index < nLocalCells; elem_index++ )
    {
        // set area and fraction on those elements too
        for( int k = 0; k < grid_corners; k++ )
        {
            int index_v_arr = grid_corners * elem_index + k;
            double x, y;
            x             = xv[index_v_arr];
            y             = yv[index_v_arr];
            double sinlat, coslat, sinlon, coslon;
            nc_sincos_degrees( y, degrees, pideg, sinlat, coslat );
            nc_sincos_degrees( x, degrees, pideg, sinlon, coslon );
            double cosphi = coslat;
            double zmult  = sinlat;
            double xmult  = cosphi * coslon;
            double ymult  = cosphi * sinlon;
            insert_vertex_folded( vertex_map, Node3D( xmult, ymult, zmult ) );
        }
    }
    int nLocalVertices = (int)vertex_map.size();
    std::vector< double* > arrays;
    EntityHandle start_vertex, vtx_handle;
    MB_CHK_SET_ERR( _readNC->readMeshIface->get_node_coords( 3, nLocalVertices, 0, start_vertex, arrays ),
                    "Failed to create local vertices" );

    vtx_handle = start_vertex;
    // Copy vertex coordinates into entity sequence coordinate arrays
    // and copy handle into vertex_map.
    double *x = arrays[0], *y = arrays[1], *z = arrays[2];
    for( auto i = vertex_map.begin(); i != vertex_map.end(); ++i )
    {
        i->second = vtx_handle;
        ++vtx_handle;
        *x = i->first.coords[0];
        ++x;
        *y = i->first.coords[1];
        ++y;
        *z = i->first.coords[2];
        ++z;
    }

    EntityHandle start_cell;
    int nv              = grid_corners;
    EntityType mdb_type = MBVERTEX;
    if( nv == 3 )
        mdb_type = MBTRI;
    else if( nv == 4 )
        mdb_type = MBQUAD;
    else if( nv > 4 )  // (nv > 4)
        mdb_type = MBPOLYGON;

    Range tmp_range;
    EntityHandle* conn_arr;

    MB_CHK_SET_ERR( _readNC->readMeshIface->get_element_connect( nLocalCells, nv, mdb_type, 0, start_cell, conn_arr ),
                    "Failed to create local cells" );
    tmp_range.insert( start_cell, start_cell + nLocalCells - 1 );

    elem_index = 0;

    for( ; elem_index < nLocalCells; elem_index++ )
    {
        for( int k = 0; k < nv; k++ )
        {
            int index_v_arr = nv * elem_index + k;
            if( nv > 1 )
            {
                double x      = xv[index_v_arr];
                double y      = yv[index_v_arr];
                double sinlat, coslat, sinlon, coslon;
                nc_sincos_degrees( y, degrees, pideg, sinlat, coslat );
                nc_sincos_degrees( x, degrees, pideg, sinlon, coslon );
                double cosphi = coslat;
                double zmult  = sinlat;
                double xmult  = cosphi * coslon;
                double ymult  = cosphi * sinlon;
                Node3D pt( xmult, ymult, zmult );
                conn_arr[elem_index * nv + k] = vertex_map[pt];
            }
        }
        EntityHandle cell = start_cell + elem_index;
        // set other tags, like xc, yc, frac, area
        /*MB_CHK_SET_ERR( mbImpl->tag_set_data( xcTag, &cell, 1, &xc[elem_index] ), "Failed to set xc tag"  );
        MB_CHK_SET_ERR( mbImpl->tag_set_data( ycTag, &cell, 1, &yc[elem_index] ), "Failed to set yc tag"  );
        MB_CHK_SET_ERR( mbImpl->tag_set_data( areaTag, &cell, 1, &area[elem_index] ), "Failed to set area tag"  );
        MB_CHK_SET_ERR( mbImpl->tag_set_data( fracTag, &cell, 1, &frac[elem_index] ), "Failed to set frac tag"  );
*/
        // set the global id too:
        int globalId = localGidCells[elem_index];

        // the centre in degrees, converted exactly as TempestOnlineMap::WriteParallelMap converts
        // the file values when it copies them into a map
        double centre[2] = { xc[elem_index], yc[elem_index] };
        for( int k = 0; k < 2; k++ )
            if( centreRadians[k] ) centre[k] *= 180.0 / M_PI;
        MB_CHK_SET_ERR( mbImpl->tag_set_data( xcTag, &cell, 1, &centre[0] ), "Failed to set GRID_CENTER_LON tag" );
        MB_CHK_SET_ERR( mbImpl->tag_set_data( ycTag, &cell, 1, &centre[1] ), "Failed to set GRID_CENTER_LAT tag" );

        MB_CHK_SET_ERR( mbImpl->tag_set_data( mGlobalIdTag, &cell, 1, &globalId ), "Failed to set global id tag" );
        if( gmId >= 0 )
        {
            int localMask = masks[elem_index];
            MB_CHK_SET_ERR( mbImpl->tag_set_data( maskTag, &cell, 1, &localMask ), "Failed to set mask tag" );
        }
    }

    MB_CHK_SET_ERR( mbImpl->add_entities( _fileSet, tmp_range ), "Failed to add new cells to current file set" );

    // modify local file set, to merge coincident vertices, and to correct repeated vertices in elements
    std::vector< Tag > tagList;
    tagList.push_back( mGlobalIdTag );
    if( gmId >= 0 ) tagList.push_back( maskTag );
    tagList.push_back( xcTag );
    tagList.push_back( ycTag );
    MB_CHK_SET_ERR( IntxUtils::remove_padded_vertices( mbImpl, _fileSet, tagList ),
                    "Failed to remove duplicate vertices" );

    MB_CHK_ERR( mbImpl->get_entities_by_dimension( _fileSet, 2, faces ) );
    Range all_verts;
    MB_CHK_ERR( mbImpl->get_connectivity( faces, all_verts ) );
    MB_CHK_ERR( mbImpl->add_entities( _fileSet, all_verts ) );
    // need to add adjacencies; TODO: fix this for all nc readers
    // copy this logic from migrate mesh in par comm graph
    Core* mb                 = (Core*)mbImpl;
    AEntityFactory* adj_fact = mb->a_entity_factory();
    if( !adj_fact->vert_elem_adjacencies() )
        adj_fact->create_vert_elem_adjacencies();
    else
    {
        for( Range::iterator it = faces.begin(); it != faces.end(); ++it )
        {
            EntityHandle eh          = *it;
            const EntityHandle* conn = NULL;
            int num_nodes            = 0;
            MB_CHK_ERR( mb->get_connectivity( eh, conn, num_nodes ) );
            adj_fact->notify_create_entity( eh, conn, num_nodes );
        }
    }

#ifdef MOAB_HAVE_MPI
    if( myPcomm )
    {
        double tol = 1.e-12;  // this is the same as static tolerance in NCHelper
        ParallelMergeMesh pmm( myPcomm, tol );
        MB_CHK_SET_ERR( pmm.merge( _fileSet,
                                   /* do not do local merge*/ false,
                                   /*  2d cells*/ 2 ),
                        "Failed to merge vertices in parallel" );

        // assign global ids only for vertices, cells have them fine
        MB_CHK_ERR( myPcomm->assign_global_ids( _fileSet, /*dim*/ 0 ) );
        // remove all sets, edges and vertices from the file set
        Range edges, vertices;
        MB_CHK_ERR( mbImpl->get_entities_by_dimension( _fileSet, 1, edges, /*recursive*/ true ) );
        MB_CHK_ERR( mbImpl->get_entities_by_dimension( _fileSet, 0, vertices, /*recursive*/ true ) );
        MB_CHK_ERR( mbImpl->remove_entities( _fileSet, edges ) );
        MB_CHK_ERR( mbImpl->remove_entities( _fileSet, vertices ) );

        Range intfSets = myPcomm->interface_sets();
        // empty intf sets
        MB_CHK_ERR( mbImpl->clear_meshset( intfSets ) );
        // delete the sets without shame :)
        //sets.merge(intfSets);
        //MB_CHK_ERR( myPcomm->delete_entities(sets) ); // will also clean shared ents !
        MB_CHK_ERR( myPcomm->delete_entities( edges ) );  // will also clean shared ents !
    }
    else
    {
        // Serial read (no ParallelComm): still number the vertices.  Consumers such as
        // Intx2MeshOnSphere::construct_covering_set() identify vertices across ranks purely
        // by GLOBAL_ID, so a mesh written out here and re-read in parallel later must carry
        // one; otherwise every vertex reads back as the tag default (-1) and migrated cells
        // collapse to a single repeated corner.
        MB_CHK_ERR( assign_local_vertex_global_ids( all_verts ) );
        MB_CHK_ERR( mbImpl->remove_entities( _fileSet, all_verts ) );
    }
#else
    MB_CHK_ERR( assign_local_vertex_global_ids( all_verts ) );
    MB_CHK_ERR( mbImpl->remove_entities( _fileSet, all_verts ) );
#endif

    return MB_SUCCESS;
}

#ifdef MOAB_HAVE_MPI
ErrorCode NCHelperScrip::redistribute_local_cells( int start_cell_idx, ParallelComm* pco )
{
    // If possible, apply Zoltan partition
#ifdef MOAB_HAVE_ZOLTAN
    if( ScdParData::RCBZOLTAN == _readNC->partMethod )
    {
        // Read grid_center_lat coordinates of cell centers
        int xCellVarId;
        int success = NCFUNC( inq_varid )( _fileId, "grid_center_lon", &xCellVarId );
        if( success ) MB_SET_ERR( MB_FAILURE, "Failed to get variable id of grid_center_lon" );
        std::vector< double > xc( nLocalCells );
        NCDF_SIZE read_start = static_cast< NCDF_SIZE >( start_cell_idx - 1 );
        NCDF_SIZE read_count = static_cast< NCDF_SIZE >( nLocalCells );
        success              = NCFUNCAG( _vara_double )( _fileId, xCellVarId, &read_start, &read_count, &xc[0] );
        if( success ) MB_SET_ERR( MB_FAILURE, "Failed to read grid_center_lat data" );

        // Read grid_center_lon coordinates of cell centers
        int yCellVarId;
        success = NCFUNC( inq_varid )( _fileId, "grid_center_lat", &yCellVarId );
        if( success ) MB_SET_ERR( MB_FAILURE, "Failed to get variable id of grid_center_lat" );
        std::vector< double > yc( nLocalCells );
        success = NCFUNCAG( _vara_double )( _fileId, yCellVarId, &read_start, &read_count, &yc[0] );
        if( success ) MB_SET_ERR( MB_FAILURE, "Failed to read grid_center_lon data" );

        // Zoltan partition using RCB; maybe more studies would be good, as to which partition
        // is better
        Interface*& mbImpl         = _readNC->mbImpl;
        DebugOutput& dbgOut        = _readNC->dbgOut;
        ZoltanPartitioner* mbZTool = new ZoltanPartitioner( mbImpl, pco, false, 0, NULL );
        std::vector< double > xCell( nLocalCells );
        std::vector< double > yCell( nLocalCells );
        std::vector< double > zCell( nLocalCells );
        double pideg = 1.;  // radians
        if( degrees ) pideg = acos( -1.0 ) / 180.0;
        double x, y, cosphi;
        for( int i = 0; i < nLocalCells; i++ )
        {
            x        = xc[i];
            y        = yc[i];
            double sinlat, coslat, sinlon, coslon;
            nc_sincos_degrees( y, degrees, pideg, sinlat, coslat );
            nc_sincos_degrees( x, degrees, pideg, sinlon, coslon );
            cosphi   = coslat;
            zCell[i] = sinlat;
            xCell[i] = cosphi * coslon;
            yCell[i] = cosphi * sinlon;
        }
        MB_CHK_SET_ERR( mbZTool->repartition( xCell, yCell, zCell, start_cell_idx, "RCB", localGidCells ),
                        "Error in Zoltan partitioning" );
        delete mbZTool;

        dbgOut.tprintf( 1, "After Zoltan partitioning, localGidCells.psize() = %d\n", (int)localGidCells.psize() );
        dbgOut.tprintf( 1, "                           localGidCells.size() = %d\n", (int)localGidCells.size() );

        // This is important: local cells are now redistributed, so nLocalCells might be different!
        nLocalCells = localGidCells.size();

        return MB_SUCCESS;
    }
#else
    UNUSED( pco );
#endif

    // By default, apply trivial partition
    localGidCells.insert( start_cell_idx, start_cell_idx + nLocalCells - 1 );

    return MB_SUCCESS;
}
#endif

} /* namespace moab */
