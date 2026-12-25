/**
 * MOAB, a Mesh-Oriented datABase, is a software component for creating,
 * storing and accessing finite element mesh data.
 *
 * Copyright 2004 Sandia Corporation.  Under the terms of Contract
 * DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government
 * retains certain rights in this software.
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public
 * License as published by the Free Software Foundation; either
 * version 2.1 of the License, or (at your option) any later version.
 *
 */

// Convergence-order verification for TempestOnlineMap::GenerateMimeticEdgeWeights /
// ApplyMimeticEdgeWeights: builds genuinely non-matching source/target meshes (so overlaps
// are partial, not identity), tags source edges with an exact geodesic edge-flux DOF
// derived from an analytical tangential vector field, runs the real map, and compares the
// mapped target edge fluxes and recovered target-cell divergence against
// independently-computed ground truth, at increasing resolution.
//
// Two independent mesh families are swept: cubed-sphere (quadrilateral cells) and
// icosahedral-dual/MPAS-style (12 pentagons + hexagons). The P0 reconstruction in
// MimeticEdgeMap.cpp is written generically against each cell's actual vertex/edge count
// (no quad-specific assumption found), so running both families is a genuine extra check
// that the scheme's convergence order isn't a quad-only artifact.

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <tuple>
#include <vector>

#include "moab/Core.hpp"
#include "moab/Remapping/TempestRemapper.hpp"
#include "moab/Remapping/TempestOnlineMap.hpp"
#include "moab/Remapping/MimeticEdgeMap.hpp"

#ifdef MOAB_HAVE_MPI
#include "moab/ParallelComm.hpp"
#endif

#ifndef IS_BUILDING_MB
#define IS_BUILDING_MB
#endif

#include "Internals.hpp"
#include "TestRunner.hpp"
#include "moab/Remapping/MimeticConvergenceFields.hpp"

using namespace moab;

void test_mimetic_convergence_study();
void test_mimetic_convergence_study_icosahedral_dual();
void test_mimetic_truncation_sweep();
void test_mimetic_partial_coverage();
void test_mimetic_coastline();
void test_mimetic_wachspress_basis_study();
void test_mimetic_bit_for_bit_option();
void test_mimetic_bit_for_bit_divided_source();

int main( int argc, char** argv )
{
#ifdef MOAB_HAVE_MPI
    MPI_Init( &argc, &argv );
#endif

    REGISTER_TEST( test_mimetic_convergence_study );
    // Not run by default: the icosahedral-dual sweep below reliably hits a known,
    // unresolved undercoverage bug in Intx2Mesh::intersect_meshes's advancing-front
    // overlap search (a vertex-only-touching source cell near a pentagon-adjacent
    // junction is never discovered, since the front only follows edge-adjacency and
    // the vertex-widening fallback only fires on mesh *boundaries*, not interior
    // gaps). Run explicitly via
    // `./mimetic_edge_map_convergence_test test_mimetic_convergence_study_icosahedral_dual`
    // once that advancing-front limitation is fixed, then re-enable here.
    REGISTER_TEST( test_mimetic_convergence_study_icosahedral_dual );
    REGISTER_TEST( test_mimetic_truncation_sweep );
    REGISTER_TEST( test_mimetic_partial_coverage );
    REGISTER_TEST( test_mimetic_coastline );
    REGISTER_TEST( test_mimetic_wachspress_basis_study );
    REGISTER_TEST( test_mimetic_bit_for_bit_option );
    REGISTER_TEST( test_mimetic_bit_for_bit_divided_source );
    int result = RUN_TESTS( argc, argv );

#ifdef MOAB_HAVE_MPI
    MPI_Finalize();
#endif
    return result;
}

namespace
{

/** A mesh family's generator: fills `mesh` at the given resolution, returns TempestRemap's
 * own error code (0 == success). Captures any fixed generator arguments (dual flag, output
 * format, etc.) so callers only ever vary the resolution. */
using MeshGenerator = std::function< int( Mesh&, int ) >;

int generate_cs_mesh( Mesh& mesh, int resolution )
{
    return GenerateCSMesh( mesh, resolution, "", "NetCDF4" );
}

int generate_icosahedral_dual_mesh( Mesh& mesh, int resolution )
{
    return GenerateICOMesh( mesh, resolution, /*fDual=*/true, "", "NetCDF4" );
}

/** Builds an N-resolution mesh via `generator`, converts it into the remapper's mesh
 * context, and adds explicit GLOBAL_ID-tagged MBEDGE entities (required by
 * EdgeDofTopology::build, not created by ConvertTempestMesh on its own). Works for any cell
 * shape ConvertTempestMesh supports (MBQUAD or MBPOLYGON) -- nothing here is quad-specific. */
/** Keeps only the faces whose vertex centroid lies within `radius` (radians) of `center`,
 * producing a regional mesh. Done on the TempestRemap mesh before ConvertTempestMesh, so the
 * remapper's cached entity ranges never reference deleted cells. Unused nodes stay in the
 * node list; they become isolated vertices that no edge or cell references. */
void cull_tempest_mesh_to_cap( Mesh& mesh, const CartVect& center, double radius )
{
    FaceVector kept;
    for( size_t f = 0; f < mesh.faces.size(); ++f )
    {
        CartVect centroid( 0.0, 0.0, 0.0 );
        const Face& face = mesh.faces[f];
        for( size_t k = 0; k < face.edges.size(); ++k )
        {
            const Node& node = mesh.nodes[face[static_cast< int >( k )]];
            centroid += CartVect( node.x, node.y, node.z );
        }
        centroid.normalize();
        if( angle_robust( center, centroid ) <= radius ) kept.push_back( face );
    }
    mesh.faces.swap( kept );
    mesh.edgemap.clear();
    mesh.revnodearray.clear();
    mesh.vecMask.clear();
    mesh.CalculateFaceAreas( false );
}

ErrorCode build_tagged_mesh( Interface* mb,
                             TempestRemapper* remapper,
                             const MeshGenerator& generator,
                             int resolution,
                             Remapper::IntersectionContext ctx,
                             Range& cells,
                             Range& edges,
                             const CartVect* capCenter = NULL,
                             double capRadius          = 0.0 )
{
    Mesh* trMesh = new Mesh();
    const int ierr = generator( *trMesh, resolution );
    if( ierr != 0 )
    {
        delete trMesh;
        MB_CHK_SET_ERR( MB_FAILURE, "Failed to generate mesh at resolution " << resolution );
    }
    if( capCenter ) cull_tempest_mesh_to_cap( *trMesh, *capCenter, capRadius );
    remapper->SetMesh( ctx, trMesh );  // remapper takes ownership
    MB_CHK_SET_ERR( remapper->ConvertTempestMesh( ctx ), "Failed to convert mesh at resolution " << resolution );

    const EntityHandle meshSet = remapper->GetMeshSet( ctx );
    MB_CHK_SET_ERR( mb->get_entities_by_dimension( meshSet, 2, cells ), "Failed to get mesh cells" );
    MB_CHK_SET_ERR( mb->get_adjacencies( cells, 1, true, edges, Interface::UNION ), "Failed to get mesh edges" );
    MB_CHK_SET_ERR( mb->add_entities( meshSet, edges ), "Failed to add edges to meshset" );

    Tag gid = mb->globalId_tag();
    int id  = 1;
    for( Range::const_iterator it = edges.begin(); it != edges.end(); ++it, ++id )
        MB_CHK_SET_ERR( mb->tag_set_data( gid, &( *it ), 1, &id ), "Failed to tag mesh edge GLOBAL_ID" );
    return MB_SUCCESS;
}

/** Tags every edge in `edges` with its exact geodesic edge-flux DOF for `field`, directed
 * from the edge's lower-GID vertex to its higher-GID vertex (matching EdgeDofTopology's own
 * "Each edge direction is from its lower endpoint vertex global ID to its higher endpoint
 * vertex global ID" convention), so the tagged value is directly usable as a unique DOF. */
ErrorCode tag_exact_edge_fluxes( Interface* mb,
                                 const Range& edges,
                                 const std::function< CartVect( const CartVect& ) >& field,
                                 Tag fluxTag )
{
    Tag gid = mb->globalId_tag();
    for( Range::const_iterator it = edges.begin(); it != edges.end(); ++it )
    {
        const EntityHandle* connectivity = NULL;
        int count                        = 0;
        MB_CHK_SET_ERR( mb->get_connectivity( *it, connectivity, count ), "Failed to get edge connectivity" );
        if( count != 2 ) MB_CHK_SET_ERR( MB_FAILURE, "Edge does not have exactly two vertices" );
        int vertexGids[2];
        MB_CHK_SET_ERR( mb->tag_get_data( gid, connectivity, 2, vertexGids ), "Failed to get edge vertex GIDs" );
        double coordinates[6];
        MB_CHK_SET_ERR( mb->get_coords( connectivity, 2, coordinates ), "Failed to get edge vertex coordinates" );
        CartVect lowPoint( coordinates ), highPoint( coordinates + 3 );
        if( vertexGids[0] > vertexGids[1] ) std::swap( lowPoint, highPoint );
        const double flux = moab_test::geodesic_edge_flux( lowPoint, highPoint, field );
        MB_CHK_SET_ERR( mb->tag_set_data( fluxTag, &( *it ), 1, &flux ), "Failed to tag exact edge flux" );
    }
    return MB_SUCCESS;
}

struct LevelResult
{
    int sourceN, targetN;
    double h;
    double edgeFluxL2Rel, edgeFluxLinf;
    double rotationFluxL2Rel, rotationFluxLinf;
    double divL1Rel, divL2Rel, divLinf;
    double rotationDivLinf;  // over constrained (completely covered) target cells only
    size_t unconstrainedCells;
    // Materialized-map diagnostics (see ConformingMapDiagnostics).
    size_t nnz;
    double maxDrop, maxReproj, maxResidual, maxCompat, maxProjection;
};

ErrorCode run_convergence_level( const MeshGenerator& generator,
                                 int sourceN,
                                 int targetN,
                                 double h,
                                 LevelResult& result,
                                 double truncationTolerance = 0.0,
                                 MimeticEdgeBasis basis     = MIMETIC_HARMONIC_BASIS )
{
    result.sourceN = sourceN;
    result.targetN = targetN;
    result.h       = h;

    Interface* mb = new ( std::nothrow ) Core;
    if( !mb ) MB_CHK_SET_ERR( MB_FAILURE, "Failed to create MOAB instance" );
#ifdef MOAB_HAVE_MPI
    ParallelComm* pcomm      = new ParallelComm( mb, MPI_COMM_SELF );
    TempestRemapper* remapper = new TempestRemapper( mb, pcomm );
#else
    TempestRemapper* remapper = new TempestRemapper( mb );
#endif
    remapper->meshValidate = true;
    MB_CHK_SET_ERR( remapper->initialize(), "Failed to initialize remapper" );

    Range srcCells, srcEdges, tgtCells, tgtEdges;
    MB_CHK_SET_ERR( build_tagged_mesh( mb, remapper, generator, sourceN, Remapper::SourceMesh, srcCells, srcEdges ),
                    "Failed to build source mesh" );
    MB_CHK_SET_ERR( build_tagged_mesh( mb, remapper, generator, targetN, Remapper::TargetMesh, tgtCells, tgtEdges ),
                    "Failed to build target mesh" );

    // Deliberately no ComputeOverlapMesh: GenerateMimeticEdgeWeights uses MOAB's native
    // Intx2MeshEdges intersection directly.
    MB_CHK_SET_ERR( remapper->ConstructCoveringSet( 1e-8, 1.0, 1.0, 0.1, false, true, 0, /*include_edges=*/true ),
                    "Failed to construct covering set" );

    TempestOnlineMap onlinemap( remapper );
    MB_CHK_SET_ERR( onlinemap.GenerateMimeticEdgeWeights( 1.0e-8, /*closedSphereTarget=*/true, "GLOBAL_ID",
                                                          "GLOBAL_ID", truncationTolerance, false, basis ),
                    "Failed to generate mimetic edge weights" );
    {
        const ConformingMapDiagnostics& d = onlinemap.GetMimeticEdgeMap().diagnostics;
        result.nnz                        = onlinemap.GetMimeticEdgeMap().corrected_nonzeros;
        result.maxDrop                    = d.max_truncation_drop;
        result.maxReproj                  = d.max_reprojection_correction;
        result.maxResidual                = d.max_conservation_residual;
        result.maxCompat                  = d.max_compatibility_residual;
        result.maxProjection              = d.max_projection_correction;
    }

    // Opt-in diagnostic dump of the materialized map, sorted for deterministic diffing --
    // used to confirm the OpenMP-threaded column loop in materialize_hdiv_conforming_map is
    // bit-for-bit identical to a single-threaded run, not just close.
    if( const char* dumpPath = std::getenv( "MIMETIC_DUMP_MATRIX" ) )
    {
        const Eigen::SparseMatrix< double, Eigen::RowMajor >& m = onlinemap.GetMimeticEdgeMap().matrix;
        std::vector< std::tuple< int, int, double > > entries;
        for( Eigen::Index r = 0; r < m.rows(); ++r )
            for( Eigen::SparseMatrix< double, Eigen::RowMajor >::InnerIterator it( m, r ); it; ++it )
                entries.push_back( std::make_tuple( static_cast< int >( it.row() ), static_cast< int >( it.col() ),
                                                      it.value() ) );
        std::sort( entries.begin(), entries.end() );
        std::ofstream out( dumpPath );
        out << std::setprecision( 17 );
        for( const auto& e : entries )
            out << std::get< 0 >( e ) << " " << std::get< 1 >( e ) << " " << std::get< 2 >( e ) << "\n";
    }

    double defval = 0.0;
    Tag srcHarmonicTag, tgtHarmonicTag, srcRotationTag, tgtRotationTag;
    MB_CHK_SET_ERR( mb->tag_get_handle( "src_harmonic_flux", 1, MB_TYPE_DOUBLE, srcHarmonicTag,
                                        MB_TAG_DENSE | MB_TAG_CREAT, &defval ),
                    "Failed to create source harmonic flux tag" );
    MB_CHK_SET_ERR( mb->tag_get_handle( "tgt_harmonic_flux", 1, MB_TYPE_DOUBLE, tgtHarmonicTag,
                                        MB_TAG_DENSE | MB_TAG_CREAT, &defval ),
                    "Failed to create target harmonic flux tag" );
    MB_CHK_SET_ERR( mb->tag_get_handle( "src_rotation_flux", 1, MB_TYPE_DOUBLE, srcRotationTag,
                                        MB_TAG_DENSE | MB_TAG_CREAT, &defval ),
                    "Failed to create source rotation flux tag" );
    MB_CHK_SET_ERR( mb->tag_get_handle( "tgt_rotation_flux", 1, MB_TYPE_DOUBLE, tgtRotationTag,
                                        MB_TAG_DENSE | MB_TAG_CREAT, &defval ),
                    "Failed to create target rotation flux tag" );

    const std::function< CartVect( const CartVect& ) > harmonicField = moab_test::harmonic_gradient_field;
    const std::function< CartVect( const CartVect& ) > rotationField =
        moab_test::rigid_rotation_field( CartVect( 0.3, -0.2, 0.5 ) );

    MB_CHK_SET_ERR( tag_exact_edge_fluxes( mb, srcEdges, harmonicField, srcHarmonicTag ),
                    "Failed to tag source harmonic edge fluxes" );
    MB_CHK_SET_ERR( tag_exact_edge_fluxes( mb, srcEdges, rotationField, srcRotationTag ),
                    "Failed to tag source rotation edge fluxes" );

    MB_CHK_SET_ERR( onlinemap.ApplyMimeticEdgeWeights( srcHarmonicTag, tgtHarmonicTag ),
                    "Failed to apply mimetic weights to harmonic field" );
    MB_CHK_SET_ERR( onlinemap.ApplyMimeticEdgeWeights( srcRotationTag, tgtRotationTag ),
                    "Failed to apply mimetic weights to rotation field" );

    // --- Edge-flux error: mapped target fluxes vs. the exact geodesic flux on the target
    // mesh's own edges, computed completely independently of the map under test. ---
    double sumSquaredError = 0.0, sumSquaredExactFlux = 0.0, maxError = 0.0;
    {
        Tag exactTgtHarmonicTag;
        MB_CHK_SET_ERR( mb->tag_get_handle( "exact_tgt_harmonic_flux", 1, MB_TYPE_DOUBLE, exactTgtHarmonicTag,
                                            MB_TAG_DENSE | MB_TAG_CREAT, &defval ),
                        "Failed to create exact target harmonic flux tag" );
        MB_CHK_SET_ERR( tag_exact_edge_fluxes( mb, tgtEdges, harmonicField, exactTgtHarmonicTag ),
                        "Failed to tag exact target harmonic edge fluxes" );
        for( Range::const_iterator it = tgtEdges.begin(); it != tgtEdges.end(); ++it )
        {
            double mapped = 0.0, exact = 0.0;
            MB_CHK_SET_ERR( mb->tag_get_data( tgtHarmonicTag, &( *it ), 1, &mapped ), "Failed to read mapped flux" );
            MB_CHK_SET_ERR( mb->tag_get_data( exactTgtHarmonicTag, &( *it ), 1, &exact ), "Failed to read exact flux" );
            const double error = mapped - exact;
            sumSquaredError += error * error;
            sumSquaredExactFlux += exact * exact;
            maxError = std::max( maxError, std::abs( error ) );
        }
    }
    result.edgeFluxL2Rel = std::sqrt( sumSquaredError / sumSquaredExactFlux );
    result.edgeFluxLinf  = maxError;

    // --- Same edge-flux L2/Linf check, but for the rigid-rotation field instead of the
    // degree-2 harmonic field. Rotation is exactly divergence-free everywhere, so the
    // divergence constraint in the H(div)-conforming correction gives the solver nothing to
    // push against for it -- this independently exercises the correction step's behavior
    // when that constraint is nearly vacuous, which the harmonic-field check above cannot
    // (its non-trivial divergence masks a corresponding class of bug; this check caught a
    // spurious edge-multiplicity scaling that
    // silently halved an already-correct raw flux whenever the divergence constraint was
    // too weak to force a compensating correction). ---
    double sumSqErrRot = 0.0, sumSqExactRot = 0.0, maxErrRot = 0.0;
    {
        Tag exactTgtRotationTag;
        MB_CHK_SET_ERR( mb->tag_get_handle( "exact_tgt_rotation_flux", 1, MB_TYPE_DOUBLE, exactTgtRotationTag,
                                            MB_TAG_DENSE | MB_TAG_CREAT, &defval ),
                        "Failed to create exact target rotation flux tag" );
        MB_CHK_SET_ERR( tag_exact_edge_fluxes( mb, tgtEdges, rotationField, exactTgtRotationTag ),
                        "Failed to tag exact target rotation edge fluxes" );
        for( Range::const_iterator it = tgtEdges.begin(); it != tgtEdges.end(); ++it )
        {
            double mapped = 0.0, exact = 0.0;
            MB_CHK_SET_ERR( mb->tag_get_data( tgtRotationTag, &( *it ), 1, &mapped ), "Failed to read mapped rotation flux" );
            MB_CHK_SET_ERR( mb->tag_get_data( exactTgtRotationTag, &( *it ), 1, &exact ), "Failed to read exact rotation flux" );
            const double error = mapped - exact;
            sumSqErrRot += error * error;
            sumSqExactRot += exact * exact;
            maxErrRot = std::max( maxErrRot, std::abs( error ) );
        }
    }
    result.rotationFluxL2Rel = std::sqrt( sumSqErrRot / sumSqExactRot );
    result.rotationFluxLinf  = maxErrRot;

    // --- Divergence error: A * (mapped target fluxes) [[exact by construction of the
    // H(div)-conforming projection]] vs. an independently-computed exact divergence
    // integral per target cell (recursive spherical-triangle quadrature, no gnomonic chart
    // machinery reused from the module under test). ---
    EdgeDofTopology targetTopology;
    MB_CHK_SET_ERR( targetTopology.build( mb, remapper->GetMeshSet( Remapper::TargetMesh ) ),
                    "Failed to build target edge topology for divergence check" );
    TargetIncidenceOperator incidence;
    MB_CHK_SET_ERR( assemble_target_incidence_operator( mb, targetTopology, incidence ),
                    "Failed to assemble target incidence operator" );

    Eigen::VectorXd mappedHarmonicFlux( static_cast< Eigen::Index >( targetTopology.edges().size() ) );
    Eigen::VectorXd mappedRotationFlux( static_cast< Eigen::Index >( targetTopology.edges().size() ) );
    for( size_t i = 0; i < targetTopology.edges().size(); ++i )
    {
        double value = 0.0;
        MB_CHK_SET_ERR( mb->tag_get_data( tgtHarmonicTag, &targetTopology.edges()[i].edge, 1, &value ),
                        "Failed to read mapped harmonic target flux" );
        mappedHarmonicFlux( static_cast< Eigen::Index >( i ) ) = value;
        MB_CHK_SET_ERR( mb->tag_get_data( tgtRotationTag, &targetTopology.edges()[i].edge, 1, &value ),
                        "Failed to read mapped rotation target flux" );
        mappedRotationFlux( static_cast< Eigen::Index >( i ) ) = value;
    }
    const Eigen::VectorXd harmonicDivergenceRhs = incidence.A * mappedHarmonicFlux;
    const Eigen::VectorXd rotationDivergenceRhs = incidence.A * mappedRotationFlux;

    Tag gid = mb->globalId_tag();
    std::map< int, EntityHandle > targetCellByGid;
    {
        std::vector< int > gids( tgtCells.size() );
        if( !gids.empty() ) MB_CHK_SET_ERR( mb->tag_get_data( gid, tgtCells, &gids[0] ), "Failed to read target cell GIDs" );
        size_t idx = 0;
        for( Range::const_iterator it = tgtCells.begin(); it != tgtCells.end(); ++it, ++idx )
            targetCellByGid[gids[idx]] = *it;
    }

    // Conservation, and with it the divergence-free property, is guaranteed only on target
    // cells the source covers completely (coverage fraction exactly 1). Intersection
    // undercoverage at coarse levels leaves a few cells partly covered and unconstrained.
    Tag coverageTag;
    MB_CHK_SET_ERR( mb->tag_get_handle( "MIMETIC_COVERAGE_FRACTION", coverageTag ), "Missing coverage fraction tag" );
    result.unconstrainedCells = 0;
    double sumAbsError = 0.0, sumAbsExact = 0.0, sumSquaredDivError = 0.0, sumSquaredExactDiv = 0.0, maxDivError = 0.0,
           maxRotDivError = 0.0;
    for( size_t row = 0; row < incidence.target_cell_gids.size(); ++row )
    {
        const int cellGid = incidence.target_cell_gids[row];
        const std::map< int, EntityHandle >::const_iterator cellIt = targetCellByGid.find( cellGid );
        if( cellIt == targetCellByGid.end() ) MB_CHK_SET_ERR( MB_FAILURE, "Could not find target cell for GID " << cellGid );
        const EntityHandle cell = cellIt->second;

        const EntityHandle* connectivity = NULL;
        int count                        = 0;
        MB_CHK_SET_ERR( mb->get_connectivity( cell, connectivity, count ), "Failed to get target cell connectivity" );
        std::vector< double > coordinates( 3 * count );
        MB_CHK_SET_ERR( mb->get_coords( connectivity, count, &coordinates[0] ), "Failed to get target cell coords" );
        std::vector< CartVect > vertices( count );
        for( int i = 0; i < count; ++i ) vertices[i] = CartVect( &coordinates[3 * i] );

        const double exactIntegral =
            moab_test::exact_cell_divergence_integral( vertices, moab_test::harmonic_gradient_divergence );
        const double discreteIntegral = harmonicDivergenceRhs( static_cast< Eigen::Index >( row ) );
        const double error            = discreteIntegral - exactIntegral;

        sumAbsError += std::abs( error );
        sumAbsExact += std::abs( exactIntegral );
        sumSquaredDivError += error * error;
        sumSquaredExactDiv += exactIntegral * exactIntegral;
        maxDivError = std::max( maxDivError, std::abs( error ) );
        double coverage = 0.0;
        MB_CHK_SET_ERR( mb->tag_get_data( coverageTag, &cell, 1, &coverage ), "Failed to read cell coverage" );
        if( coverage == 1.0 )
            maxRotDivError =
                std::max( maxRotDivError, std::abs( rotationDivergenceRhs( static_cast< Eigen::Index >( row ) ) ) );
        else
            ++result.unconstrainedCells;
    }
    result.divL1Rel        = sumAbsError / sumAbsExact;
    result.divL2Rel        = std::sqrt( sumSquaredDivError ) / std::sqrt( sumSquaredExactDiv );
    result.divLinf         = maxDivError;
    result.rotationDivLinf = maxRotDivError;

    delete remapper;  // deletes source/target Mesh objects (owned)
#ifdef MOAB_HAVE_MPI
    delete pcomm;
#endif
    delete mb;
    return MB_SUCCESS;
}

}  // namespace

namespace
{
// Smooth bump b = exp(1 - 1/(1 - s^2)), s = theta/theta0 (theta the arc distance from
// `center`), zero for s >= 1. Supported strictly inside the source cap, its gradient field
// has no flux through the cap's rim, so it is valid data for coastline mode, and its exact
// flux is known on every target edge, covered or not.
struct BumpField
{
    CartVect center;
    double theta0;

    double value( const CartVect& point ) const
    {
        CartVect p = point;
        p.normalize();
        const double s = angle_robust( center, p ) / theta0;
        return s < 1.0 ? std::exp( 1.0 - 1.0 / ( 1.0 - s * s ) ) : 0.0;
    }
    // Surface gradient: db/dtheta along the unit tangent pointing away from `center`.
    CartVect gradient( const CartVect& point ) const
    {
        CartVect p = point;
        p.normalize();
        const double theta = angle_robust( center, p ), s = theta / theta0;
        if( s >= 1.0 || theta < 1.0e-14 ) return CartVect( 0.0, 0.0, 0.0 );
        CartVect away = -1.0 * moab_test::tangential_project( p, center );
        away.normalize();
        const double q = 1.0 - s * s;
        return ( value( p ) * ( -2.0 * s / ( q * q ) ) / theta0 ) * away;
    }
};

// Flux of the divergence-free field r x grad(b) through the arc low -> high, in closed form:
// with the outward-for-CCW normal n = t x r, (r x grad b) . n = -grad b . t, so the flux is
// b(low) - b(high). Source data built this way telescopes to exactly zero divergence.
ErrorCode tag_bump_stream_fluxes( Interface* mb, const Range& edges, const BumpField& bump, Tag fluxTag )
{
    Tag gid = mb->globalId_tag();
    for( Range::const_iterator it = edges.begin(); it != edges.end(); ++it )
    {
        const EntityHandle* connectivity = NULL;
        int count                        = 0;
        MB_CHK_SET_ERR( mb->get_connectivity( *it, connectivity, count ), "Failed to get edge connectivity" );
        if( count != 2 ) MB_CHK_SET_ERR( MB_FAILURE, "Edge does not have exactly two vertices" );
        int vertexGids[2];
        MB_CHK_SET_ERR( mb->tag_get_data( gid, connectivity, 2, vertexGids ), "Failed to get edge vertex GIDs" );
        double coordinates[6];
        MB_CHK_SET_ERR( mb->get_coords( connectivity, 2, coordinates ), "Failed to get edge vertex coordinates" );
        CartVect lowPoint( coordinates ), highPoint( coordinates + 3 );
        if( vertexGids[0] > vertexGids[1] ) std::swap( lowPoint, highPoint );
        const double flux = bump.value( lowPoint ) - bump.value( highPoint );
        MB_CHK_SET_ERR( mb->tag_set_data( fluxTag, &( *it ), 1, &flux ), "Failed to tag stream edge flux" );
    }
    return MB_SUCCESS;
}

enum CapCull
{
    CULL_SOURCE,
    CULL_TARGET,
    CULL_NONE
};

struct PartialCoverageResult
{
    size_t targetCells, constrainedCells;
    size_t targetWhole, targetPartial, targetUncovered;
    size_t sourceWhole, sourcePartial, sourceUnused;
    double maxConservationResidual, maxCompatibilityResidual;
    double edgeFluxL2Rel;           // harmonic field, fully covered target edges only
    double maxRotationDivergence;   // |A w| for the divergence-free field on all-covered cells
    size_t allCoveredCells;
    size_t cellsWithCoveredEdge, noFluxSourceEdges;
    // Bump fields, measured over every target edge and cell (their exact flux is zero
    // outside the source, so uncovered edges count too).
    double bumpFluxL2Rel;               // divergent field grad(b)
    double bumpDivL2Rel;                // its per-cell divergence
    double maxBumpStreamDivergence;     // |A w| of the divergence-free field, all cells
    double maxBumpStreamDivergenceCov;  // the same, on cells with a covered edge only
};

/** Maps CS(sourceN) onto CS(targetN) with the source or target culled to a spherical cap
 * (or neither), so the source covers the target only partly (CULL_SOURCE) or the target lies
 * inside the source (CULL_TARGET). `coastline` selects GenerateMimeticEdgeWeights' coastline
 * mode. */
ErrorCode run_partial_coverage_case( int sourceN, int targetN, CapCull cull, bool coastline, double tau,
                                     PartialCoverageResult& r )
{
    const bool cullSource = cull == CULL_SOURCE;
    Interface* mb = new ( std::nothrow ) Core;
    if( !mb ) MB_CHK_SET_ERR( MB_FAILURE, "Failed to create MOAB instance" );
#ifdef MOAB_HAVE_MPI
    ParallelComm* pcomm      = new ParallelComm( mb, MPI_COMM_SELF );
    TempestRemapper* remapper = new TempestRemapper( mb, pcomm );
#else
    TempestRemapper* remapper = new TempestRemapper( mb );
#endif
    remapper->meshValidate = true;
    MB_CHK_SET_ERR( remapper->initialize(), "Failed to initialize remapper" );

    // Cap off-axis from the cubed-sphere faces, so its rim crosses cells at generic angles.
    CartVect center( 1.0, 0.6, 0.35 );
    center.normalize();
    const double radius = 0.9;
    Range srcCells, srcEdges, tgtCells, tgtEdges;
    MB_CHK_ERR( build_tagged_mesh( mb, remapper, generate_cs_mesh, sourceN, Remapper::SourceMesh, srcCells, srcEdges,
                                   cullSource ? &center : NULL, radius ) );
    MB_CHK_ERR( build_tagged_mesh( mb, remapper, generate_cs_mesh, targetN, Remapper::TargetMesh, tgtCells, tgtEdges,
                                   cull == CULL_TARGET ? &center : NULL, radius ) );
    MB_CHK_SET_ERR( remapper->ConstructCoveringSet( 1e-8, 1.0, 1.0, 0.1, false, true, 0, /*include_edges=*/true ),
                    "Failed to construct covering set" );

    TempestOnlineMap onlinemap( remapper );
    MB_CHK_SET_ERR( onlinemap.GenerateMimeticEdgeWeights( 1.0e-8, true, "GLOBAL_ID", "GLOBAL_ID", tau, coastline ),
                    "Failed to generate mimetic edge weights under partial coverage" );
    const ConformingMapDiagnostics& d = onlinemap.GetMimeticEdgeMap().diagnostics;
    r.targetCells              = tgtCells.size();
    r.constrainedCells         = onlinemap.GetMimeticConstrainedCellCount();
    r.maxConservationResidual  = d.max_conservation_residual;
    r.maxCompatibilityResidual = d.max_compatibility_residual;
    r.noFluxSourceEdges        = onlinemap.GetMimeticNoFluxSourceEdgeCount();
    const std::vector< double >& ft = onlinemap.GetMimeticTargetEdgeFractions();
    const std::vector< double >& fs = onlinemap.GetMimeticSourceEdgeFractions();
    r.targetWhole = r.targetPartial = r.targetUncovered = 0;
    r.sourceWhole = r.sourcePartial = r.sourceUnused = 0;
    for( size_t i = 0; i < ft.size(); ++i )
        ( ft[i] == 1.0 ? r.targetWhole : ( ft[i] > 0.0 ? r.targetPartial : r.targetUncovered ) )++;
    for( size_t i = 0; i < fs.size(); ++i )
        ( fs[i] >= 1.0 - 1.0e-12 ? r.sourceWhole : ( fs[i] > 0.0 ? r.sourcePartial : r.sourceUnused ) )++;

    double zero = 0.0;
    Tag srcH, tgtH, exactH, srcR, tgtR, coverage;
    MB_CHK_ERR( mb->tag_get_handle( "pc_src_h", 1, MB_TYPE_DOUBLE, srcH, MB_TAG_DENSE | MB_TAG_CREAT, &zero ) );
    MB_CHK_ERR( mb->tag_get_handle( "pc_tgt_h", 1, MB_TYPE_DOUBLE, tgtH, MB_TAG_DENSE | MB_TAG_CREAT, &zero ) );
    MB_CHK_ERR( mb->tag_get_handle( "pc_exact_h", 1, MB_TYPE_DOUBLE, exactH, MB_TAG_DENSE | MB_TAG_CREAT, &zero ) );
    MB_CHK_ERR( mb->tag_get_handle( "pc_src_r", 1, MB_TYPE_DOUBLE, srcR, MB_TAG_DENSE | MB_TAG_CREAT, &zero ) );
    MB_CHK_ERR( mb->tag_get_handle( "pc_tgt_r", 1, MB_TYPE_DOUBLE, tgtR, MB_TAG_DENSE | MB_TAG_CREAT, &zero ) );
    MB_CHK_SET_ERR( mb->tag_get_handle( "MIMETIC_COVERAGE_FRACTION", coverage ), "Missing coverage fraction tag" );
    const std::function< CartVect( const CartVect& ) > harmonic = moab_test::harmonic_gradient_field;
    const std::function< CartVect( const CartVect& ) > rotation =
        moab_test::rigid_rotation_field( CartVect( 0.3, -0.2, 0.5 ) );
    MB_CHK_ERR( tag_exact_edge_fluxes( mb, srcEdges, harmonic, srcH ) );
    MB_CHK_ERR( tag_exact_edge_fluxes( mb, srcEdges, rotation, srcR ) );
    MB_CHK_ERR( tag_exact_edge_fluxes( mb, tgtEdges, harmonic, exactH ) );
    MB_CHK_ERR( onlinemap.ApplyMimeticEdgeWeights( srcH, tgtH ) );
    MB_CHK_ERR( onlinemap.ApplyMimeticEdgeWeights( srcR, tgtR ) );

    // The bump is centred on the cap with support radius 0.7, well inside the 0.9 cap.
    BumpField bump;
    bump.center = center;
    bump.theta0 = 0.7;
    const std::function< CartVect( const CartVect& ) > bumpGradient = [&bump]( const CartVect& p ) {
        return bump.gradient( p );
    };
    Tag srcB, tgtB, exactB, srcS, tgtS;
    MB_CHK_ERR( mb->tag_get_handle( "pc_src_b", 1, MB_TYPE_DOUBLE, srcB, MB_TAG_DENSE | MB_TAG_CREAT, &zero ) );
    MB_CHK_ERR( mb->tag_get_handle( "pc_tgt_b", 1, MB_TYPE_DOUBLE, tgtB, MB_TAG_DENSE | MB_TAG_CREAT, &zero ) );
    MB_CHK_ERR( mb->tag_get_handle( "pc_exact_b", 1, MB_TYPE_DOUBLE, exactB, MB_TAG_DENSE | MB_TAG_CREAT, &zero ) );
    MB_CHK_ERR( mb->tag_get_handle( "pc_src_s", 1, MB_TYPE_DOUBLE, srcS, MB_TAG_DENSE | MB_TAG_CREAT, &zero ) );
    MB_CHK_ERR( mb->tag_get_handle( "pc_tgt_s", 1, MB_TYPE_DOUBLE, tgtS, MB_TAG_DENSE | MB_TAG_CREAT, &zero ) );
    MB_CHK_ERR( tag_exact_edge_fluxes( mb, srcEdges, bumpGradient, srcB ) );
    MB_CHK_ERR( tag_exact_edge_fluxes( mb, tgtEdges, bumpGradient, exactB ) );
    MB_CHK_ERR( tag_bump_stream_fluxes( mb, srcEdges, bump, srcS ) );
    MB_CHK_ERR( onlinemap.ApplyMimeticEdgeWeights( srcB, tgtB ) );
    MB_CHK_ERR( onlinemap.ApplyMimeticEdgeWeights( srcS, tgtS ) );
    {
        double be = 0.0, bx = 0.0;
        for( Range::const_iterator it = tgtEdges.begin(); it != tgtEdges.end(); ++it )
        {
            double mapped = 0.0, exact = 0.0;
            MB_CHK_ERR( mb->tag_get_data( tgtB, &( *it ), 1, &mapped ) );
            MB_CHK_ERR( mb->tag_get_data( exactB, &( *it ), 1, &exact ) );
            be += ( mapped - exact ) * ( mapped - exact );
            bx += exact * exact;
        }
        r.bumpFluxL2Rel = std::sqrt( be / bx );
    }

    double se = 0.0, sx = 0.0;
    for( Range::const_iterator it = tgtEdges.begin(); it != tgtEdges.end(); ++it )
    {
        double f = 0.0, mapped = 0.0, exact = 0.0;
        MB_CHK_ERR( mb->tag_get_data( coverage, &( *it ), 1, &f ) );
        if( f != 1.0 ) continue;
        MB_CHK_ERR( mb->tag_get_data( tgtH, &( *it ), 1, &mapped ) );
        MB_CHK_ERR( mb->tag_get_data( exactH, &( *it ), 1, &exact ) );
        se += ( mapped - exact ) * ( mapped - exact );
        sx += exact * exact;
    }
    r.edgeFluxL2Rel = sx > 0.0 ? std::sqrt( se / sx ) : 0.0;

    // Divergence of the mapped divergence-free field on every target cell whose edges are
    // all fully covered: these are the constrained cells, where it must vanish to roundoff.
    EdgeDofTopology tgtTopology;
    MB_CHK_ERR( tgtTopology.build( mb, remapper->GetMeshSet( Remapper::TargetMesh ) ) );
    std::map< EntityHandle, double > cellSum, bumpDiv, bumpExactDiv, streamDiv;
    std::map< EntityHandle, bool > cellCovered, cellTouched;
    for( size_t i = 0; i < tgtTopology.incidences().size(); ++i )
    {
        const CellEdgeIncidence& inc = tgtTopology.incidences()[i];
        double f = 0.0, w = 0.0, wb = 0.0, xb = 0.0, ws = 0.0;
        MB_CHK_ERR( mb->tag_get_data( coverage, &inc.edge, 1, &f ) );
        MB_CHK_ERR( mb->tag_get_data( tgtR, &inc.edge, 1, &w ) );
        MB_CHK_ERR( mb->tag_get_data( tgtB, &inc.edge, 1, &wb ) );
        MB_CHK_ERR( mb->tag_get_data( exactB, &inc.edge, 1, &xb ) );
        MB_CHK_ERR( mb->tag_get_data( tgtS, &inc.edge, 1, &ws ) );
        if( !cellCovered.count( inc.cell ) ) cellCovered[inc.cell] = true;
        if( f != 1.0 ) cellCovered[inc.cell] = false;
        if( f > 0.0 ) cellTouched[inc.cell] = true;
        cellSum[inc.cell] += inc.orientation * w;
        bumpDiv[inc.cell] += inc.orientation * wb;
        bumpExactDiv[inc.cell] += inc.orientation * xb;
        streamDiv[inc.cell] += inc.orientation * ws;
    }
    {
        double de = 0.0, dx = 0.0;
        r.maxBumpStreamDivergence = r.maxBumpStreamDivergenceCov = 0.0;
        for( std::map< EntityHandle, double >::const_iterator it = bumpDiv.begin(); it != bumpDiv.end(); ++it )
        {
            const double exact = bumpExactDiv[it->first];
            de += ( it->second - exact ) * ( it->second - exact );
            dx += exact * exact;
            const double sd = std::fabs( streamDiv[it->first] );
            r.maxBumpStreamDivergence = std::max( r.maxBumpStreamDivergence, sd );
            if( cellTouched.count( it->first ) )
                r.maxBumpStreamDivergenceCov = std::max( r.maxBumpStreamDivergenceCov, sd );
        }
        r.bumpDivL2Rel         = std::sqrt( de / dx );
        r.cellsWithCoveredEdge = cellTouched.size();
    }
    r.maxRotationDivergence = 0.0;
    r.allCoveredCells       = 0;
    for( std::map< EntityHandle, bool >::const_iterator it = cellCovered.begin(); it != cellCovered.end(); ++it )
        if( it->second )
        {
            ++r.allCoveredCells;
            r.maxRotationDivergence = std::max( r.maxRotationDivergence, std::fabs( cellSum[it->first] ) );
        }

    delete remapper;
#ifdef MOAB_HAVE_MPI
    delete pcomm;
#endif
    delete mb;
    return MB_SUCCESS;
}
}  // namespace

// Partial coverage, both directions. A cap-culled source covering only part of a full
// target must still produce a map: exactly conservative on the fully covered target cells,
// a fraction for every target edge (some 1, some partial, some 0), and no centering because
// the covered region is open. The reverse, a cap-culled target inside a full source, must
// cover every target edge and use only part of the source edges.
void test_mimetic_partial_coverage()
{
    for( int direction = 0; direction < 2; ++direction )
    {
        const bool cullSource = direction == 0;
        PartialCoverageResult r;
        CHECK_ERR( run_partial_coverage_case( 16, 18, cullSource ? CULL_SOURCE : CULL_TARGET, false,
                                              MIMETIC_DEFAULT_TRUNCATION_TOLERANCE, r ) );
        std::cout << "[mimetic-partial] " << ( cullSource ? "regional source -> global target"
                                                          : "global source -> regional target" )
                  << ": target cells " << r.targetCells << ", constrained " << r.constrainedCells
                  << ", all-edges-covered " << r.allCoveredCells << "; target edges whole/partial/none "
                  << r.targetWhole << "/" << r.targetPartial << "/" << r.targetUncovered
                  << "; source edges whole/partial/unused " << r.sourceWhole << "/" << r.sourcePartial << "/"
                  << r.sourceUnused << "; residual " << r.maxConservationResidual << ", compat "
                  << r.maxCompatibilityResidual << ", edgeFluxL2Rel " << r.edgeFluxL2Rel
                  << ", div-free max|Aw| " << r.maxRotationDivergence << "\n";
        CHECK( r.maxConservationResidual <= 1.0e-12 );
        // open covered region: no closed component globally; only truncated-patch round-off
        CHECK( r.maxCompatibilityResidual <= 1.0e-14 );
        CHECK( r.maxRotationDivergence <= 1.0e-12 );
        // Same meshes on the full sphere give 4.67e-3 (test_mimetic_truncation_sweep, 16/18);
        // measured here 4.59e-3 and 4.65e-3. Coverage must not degrade covered-edge accuracy.
        CHECK( r.edgeFluxL2Rel < 6.0e-3 );
        if( cullSource )
        {
            CHECK( r.constrainedCells > 0 && r.constrainedCells < r.targetCells );
            CHECK( r.targetWhole > 0 && r.targetPartial > 0 && r.targetUncovered > 0 );
            CHECK_EQUAL( r.constrainedCells, r.allCoveredCells );
        }
        else
        {
            CHECK_EQUAL( r.targetCells, r.constrainedCells );
            CHECK( r.targetPartial == 0 && r.targetUncovered == 0 );
            CHECK( r.sourcePartial > 0 && r.sourceUnused > 0 );
        }
    }
}

// Coastline mode on a cap-culled source over a full target. The source rim is a no-flux
// wall, so every target cell with a covered edge is constrained, partly covered ones
// included, and the constrained region closes up into one singular component whose
// divergence data must be compatible without repair. A smooth bump field supported inside
// the cap is valid coastline data with a known exact flux on every target edge: its
// divergence-free part must map to zero divergence on every target cell, and its divergent
// part must be about as accurate as the same field mapped between the full meshes.
void test_mimetic_coastline()
{
    const char* labels[4] = { "full sphere", "regional source, partial", "regional source, coastline",
                              "regional target, coastline" };
    const CapCull culls[4] = { CULL_NONE, CULL_SOURCE, CULL_SOURCE, CULL_TARGET };
    const bool coast[4]    = { false, false, true, true };
    PartialCoverageResult r[4];
    for( int k = 0; k < 4; ++k )
    {
        CHECK_ERR( run_partial_coverage_case( 16, 18, culls[k], coast[k], MIMETIC_DEFAULT_TRUNCATION_TOLERANCE, r[k] ) );
        std::cout << "[mimetic-coastline] " << labels[k] << ": target cells " << r[k].targetCells << ", constrained "
                  << r[k].constrainedCells << ", with covered edge " << r[k].cellsWithCoveredEdge
                  << ", all-edges-covered " << r[k].allCoveredCells << ", no-flux source edges "
                  << r[k].noFluxSourceEdges << "; residual " << r[k].maxConservationResidual << ", compat "
                  << r[k].maxCompatibilityResidual << "; bump flux L2 " << r[k].bumpFluxL2Rel << ", bump div L2 "
                  << r[k].bumpDivL2Rel << ", stream max|Aw| all " << r[k].maxBumpStreamDivergence
                  << " covered " << r[k].maxBumpStreamDivergenceCov << "\n";
    }
    const PartialCoverageResult &full = r[0], &partial = r[1], &coastline = r[2], &inside = r[3];

    CHECK( coastline.maxConservationResidual <= 1.0e-12 );
    CHECK( coastline.maxCompatibilityResidual <= 1.0e-12 );
    CHECK( coastline.noFluxSourceEdges > 0 );
    CHECK_EQUAL( coastline.cellsWithCoveredEdge, coastline.constrainedCells );
    CHECK( coastline.constrainedCells > coastline.allCoveredCells );
    CHECK( coastline.maxBumpStreamDivergence <= 1.0e-12 );
    // Without coastline mode the partly covered cells are unconstrained and pick up the
    // corrections of their constrained neighbours (measured 3.8e-4).
    CHECK( partial.maxBumpStreamDivergenceCov > 1.0e-6 );
    // Measured 0.111606 / 0.326771 against 0.111607 / 0.326771 on the full meshes; the bump is
    // coarse at CS16, so these compare the modes rather than measure convergence.
    CHECK( coastline.bumpFluxL2Rel <= 1.01 * full.bumpFluxL2Rel );
    CHECK( coastline.bumpDivL2Rel <= 1.01 * full.bumpDivL2Rel );

    // A full source has no rim: coastline mode then changes nothing.
    CHECK_EQUAL( (size_t)0, inside.noFluxSourceEdges );
    CHECK_EQUAL( inside.targetCells, inside.constrainedCells );
    CHECK( inside.maxBumpStreamDivergence <= 1.0e-12 );
}

void test_mimetic_convergence_study()
{
    // Resolution ceiling of 8 keeps this a routine test. The lossless (tau = 0) map is
    // mathematically dense, so the number of nonzeros alone grows as source_edges x
    // target_edges even though the Schur solve is sparse; the error tables below are the
    // reference the truncation sweep in test_mimetic_truncation_sweep is checked against.
    // At 4/6 the intersection leaves 18 target cells partly covered; they are left
    // unconstrained (no conservation), so rotationDivLinf is measured on covered cells only.
    const std::vector< int > sourceResolutions = { 3, 4, 6, 8 };
    std::vector< LevelResult > results( sourceResolutions.size() );

    for( size_t level = 0; level < sourceResolutions.size(); ++level )
    {
        const int sourceN = sourceResolutions[level];
        const int targetN = sourceN + 2;
        const double h     = M_PI / ( 2.0 * sourceN );
        ErrorCode rval = run_convergence_level( generate_cs_mesh, sourceN, targetN, h, results[level] );
        CHECK_ERR( rval );
    }

    std::cout << "\n[mimetic-convergence] resolution h edgeFluxL2Rel edgeFluxLinf "
                 "rotationFluxL2Rel rotationFluxLinf divL1Rel divL2Rel divLinf rotationDivLinf\n";
    for( size_t level = 0; level < results.size(); ++level )
    {
        const LevelResult& r = results[level];
        std::cout << "[mimetic-convergence] src=" << r.sourceN << " tgt=" << r.targetN << " h=" << r.h
                  << " edgeFluxL2Rel=" << r.edgeFluxL2Rel << " edgeFluxLinf=" << r.edgeFluxLinf
                  << " rotationFluxL2Rel=" << r.rotationFluxL2Rel << " rotationFluxLinf=" << r.rotationFluxLinf
                  << " divL1Rel=" << r.divL1Rel << " divL2Rel=" << r.divL2Rel << " divLinf=" << r.divLinf
                  << " rotationDivLinf=" << r.rotationDivLinf << " unconstrained=" << r.unconstrainedCells << "\n";
    }

    std::cout << "[mimetic-convergence] consecutive-level rates (log(e_coarse/e_fine)/log(h_coarse/h_fine))\n";
    for( size_t level = 1; level < results.size(); ++level )
    {
        const LevelResult& coarse = results[level - 1];
        const LevelResult& fine   = results[level];
        const double logh         = std::log( coarse.h / fine.h );
        std::cout << "[mimetic-convergence] " << coarse.sourceN << "->" << fine.sourceN
                  << " edgeFluxL2Rate=" << std::log( coarse.edgeFluxL2Rel / fine.edgeFluxL2Rel ) / logh
                  << " edgeFluxLinfRate=" << std::log( coarse.edgeFluxLinf / fine.edgeFluxLinf ) / logh
                  << " rotationFluxL2Rate=" << std::log( coarse.rotationFluxL2Rel / fine.rotationFluxL2Rel ) / logh
                  << " divL1Rate=" << std::log( coarse.divL1Rel / fine.divL1Rel ) / logh
                  << " divL2Rate=" << std::log( coarse.divL2Rel / fine.divL2Rel ) / logh
                  << " divLinfRate=" << std::log( coarse.divLinf / fine.divLinf ) / logh << "\n";
    }

    // The rigid-rotation field is exactly divergence-free: the recovered discrete
    // divergence must stay at quadrature/roundoff noise level at every resolution, not
    // merely shrink.
    for( size_t level = 0; level < results.size(); ++level )
        CHECK( results[level].rotationDivLinf < 1.0e-6 );

    // The target-cell divergence recovered from the mapped fluxes converges at second order
    // against the independent analytical divergence integral -- measured consecutive-level
    // rates on this machine are divL1Rate in [1.89, 2.08] and divL2Rate in [1.84, 1.97]
    // across all three transitions in this sweep. Assert comfortably below that observed
    // range (catches a real regression; tolerates normal coarse-mesh noise). The edge-flux
    // L2-relative metric is reported above but not asserted here: it stalls around 0.11-0.13
    // rather than shrinking at this resolution range (whether that is expected behavior of
    // the conforming projection or a separate limitation is still open).
    for( size_t level = 1; level < results.size(); ++level )
    {
        const LevelResult& coarse = results[level - 1];
        const LevelResult& fine   = results[level];
        const double logh         = std::log( coarse.h / fine.h );
        const double divL1Rate    = std::log( coarse.divL1Rel / fine.divL1Rel ) / logh;
        const double divL2Rate    = std::log( coarse.divL2Rel / fine.divL2Rel ) / logh;
        CHECK( divL1Rate > 1.5 );
        CHECK( divL2Rate > 1.5 );
    }
}

// Truncation sweep: for each CS level, build the lossless map (tau = 0) and the maps at a
// few candidate tolerances, print entries/column, dropped mass, re-projection size,
// conservation residual and the edge-flux errors, and ASSERT that the production default
// (MIMETIC_DEFAULT_TRUNCATION_TOLERANCE) changes the edge-flux L2/Linf error by at most 1%
// of its lossless value while conserving to round-off. This is the gate that fixes the
// default; mbtempest --verify only prints.
void test_mimetic_truncation_sweep()
{
    // Levels start at src=8: at src=4/tgt=6 the intersection leaves 18 target cells partly
    // covered, so those cells are unconstrained and the level does not exercise a closed,
    // fully conserved map. From 8/10 on coverage is complete and maxCompat is ~1e-15.
    const int levels[3][2] = { { 8, 10 }, { 12, 14 }, { 16, 18 } };
    const double taus[3]   = { 1.0e-7, 1.0e-6, 1.0e-5 };
    std::cout << "\n[mimetic-truncation] src tgt tau nnz entries/col maxDrop maxReproj maxResidual maxCompat "
                 "edgeFluxL2Rel edgeFluxLinf divL2Rel\n";
    for( int level = 0; level < 3; ++level )
    {
        const int sourceN = levels[level][0], targetN = levels[level][1];
        const double h            = M_PI / ( 2.0 * sourceN );
        const double sourceEdges  = 2.0 * 6.0 * sourceN * sourceN;
        LevelResult reference;  // tau = 0: the lossless reference for this level
        CHECK_ERR( run_convergence_level( generate_cs_mesh, sourceN, targetN, h, reference, 0.0 ) );
        std::cout << "[mimetic-truncation] " << sourceN << " " << targetN << " 0 " << reference.nnz << " "
                  << reference.nnz / sourceEdges << " 0 0 " << reference.maxResidual << " " << reference.maxCompat
                  << " " << reference.edgeFluxL2Rel << " " << reference.edgeFluxLinf << " " << reference.divL2Rel
                  << "\n";
        CHECK( reference.maxCompat <= 1.0e-12 );  // complete coverage: the premise of the gate below
        for( int k = 0; k < 3; ++k )
        {
            LevelResult r;
            CHECK_ERR( run_convergence_level( generate_cs_mesh, sourceN, targetN, h, r, taus[k] ) );
            std::cout << "[mimetic-truncation] " << sourceN << " " << targetN << " " << taus[k] << " " << r.nnz << " "
                      << r.nnz / sourceEdges << " " << r.maxDrop << " " << r.maxReproj << " " << r.maxResidual << " "
                      << r.maxCompat << " " << r.edgeFluxL2Rel << " " << r.edgeFluxLinf << " " << r.divL2Rel << "\n";
            CHECK( r.maxResidual <= 1.0e-12 );
            if( taus[k] == MIMETIC_DEFAULT_TRUNCATION_TOLERANCE )
            {
                CHECK( r.edgeFluxL2Rel <= 1.01 * reference.edgeFluxL2Rel );
                CHECK( r.edgeFluxLinf <= 1.01 * reference.edgeFluxLinf );
            }
        }
    }
}

void test_mimetic_convergence_study_icosahedral_dual()
{
    // Icosahedral-dual (MPAS-style) meshes: 12 pentagons + hexagons, face count
    // 10*resolution^2 + 2 (measured: res 2->42, 3->92, 4->162, 5->252, 6->362). Unlike the
    // CS sweep's "+2" target offset, a "+1" offset here already yields a genuinely
    // non-matching, non-nested overlap, since icosahedral subdivision does not produce
    // nested grids the way the CS sweep's choice needed to guard against. The resolution
    // ceiling keeps the lossless (dense) reference map small enough for a routine test.
    //
    // h is the square root of the mean cell area (4*pi/num_faces), a characteristic linear
    // cell size directly comparable to the CS sweep's h = pi/(2*sourceN) (which is itself
    // within ~8% of the same quantity for the CS family, confirmed by direct computation).
    const std::vector< int > sourceResolutions = { 8, 16 };
    std::vector< LevelResult > results( sourceResolutions.size() );

    for( size_t level = 0; level < sourceResolutions.size(); ++level )
    {
        const int sourceN       = sourceResolutions[level];
        const int targetN       = sourceN + 1;
        const double numFaces   = 10.0 * sourceN * sourceN + 2.0;
        const double h          = std::sqrt( 4.0 * M_PI / numFaces );
        ErrorCode rval = run_convergence_level( generate_icosahedral_dual_mesh, sourceN, targetN, h, results[level] );
        CHECK_ERR( rval );
    }

    std::cout << "\n[mimetic-convergence-icod] resolution h edgeFluxL2Rel edgeFluxLinf "
                 "rotationFluxL2Rel rotationFluxLinf divL1Rel divL2Rel divLinf rotationDivLinf\n";
    for( size_t level = 0; level < results.size(); ++level )
    {
        const LevelResult& r = results[level];
        std::cout << "[mimetic-convergence-icod] src=" << r.sourceN << " tgt=" << r.targetN << " h=" << r.h
                  << " edgeFluxL2Rel=" << r.edgeFluxL2Rel << " edgeFluxLinf=" << r.edgeFluxLinf
                  << " rotationFluxL2Rel=" << r.rotationFluxL2Rel << " rotationFluxLinf=" << r.rotationFluxLinf
                  << " divL1Rel=" << r.divL1Rel << " divL2Rel=" << r.divL2Rel << " divLinf=" << r.divLinf
                  << " rotationDivLinf=" << r.rotationDivLinf << " unconstrained=" << r.unconstrainedCells << "\n";
    }

    std::cout << "[mimetic-convergence-icod] consecutive-level rates (log(e_coarse/e_fine)/log(h_coarse/h_fine))\n";
    for( size_t level = 1; level < results.size(); ++level )
    {
        const LevelResult& coarse = results[level - 1];
        const LevelResult& fine   = results[level];
        const double logh         = std::log( coarse.h / fine.h );
        std::cout << "[mimetic-convergence-icod] " << coarse.sourceN << "->" << fine.sourceN
                  << " edgeFluxL2Rate=" << std::log( coarse.edgeFluxL2Rel / fine.edgeFluxL2Rel ) / logh
                  << " edgeFluxLinfRate=" << std::log( coarse.edgeFluxLinf / fine.edgeFluxLinf ) / logh
                  << " rotationFluxL2Rate=" << std::log( coarse.rotationFluxL2Rel / fine.rotationFluxL2Rel ) / logh
                  << " divL1Rate=" << std::log( coarse.divL1Rel / fine.divL1Rel ) / logh
                  << " divL2Rate=" << std::log( coarse.divL2Rel / fine.divL2Rel ) / logh
                  << " divLinfRate=" << std::log( coarse.divLinf / fine.divLinf ) / logh << "\n";
    }

    // Same exact-identity sanity check as the CS sweep: the rigid-rotation field is exactly
    // divergence-free regardless of cell shape, so this must hold on pentagons/hexagons too.
    for( size_t level = 0; level < results.size(); ++level )
        CHECK( results[level].rotationDivLinf < 1.0e-6 );

    // NOTE: no rate-based regression assertions yet for this mesh family; add the same kind
    // of conservative floor the CS sweep has once its rates are established.
}

// Same CS sweep as test_mimetic_convergence_study, run with every reconstruction basis. The
// Wachspress and conforming harmonic bases have a single valued flux trace on every source
// edge, so their raw maps already meet the target divergence constraint on the cells the
// source covers and the conforming projection moves them only by round-off. The harmonic
// basis's trace jumps across source edges, so its projection is a real correction. All must
// converge.
void test_mimetic_wachspress_basis_study()
{
    const std::vector< int > sourceResolutions = { 3, 4, 6, 8 };
    const MimeticEdgeBasis bases[3]            = { MIMETIC_HARMONIC_BASIS, MIMETIC_WACHSPRESS_BASIS,
                                                   MIMETIC_CONFORMING_HARMONIC_BASIS };
    const char* names[3]                       = { "harmonic", "wachspress", "conforming_harmonic" };
    std::vector< LevelResult > results[3];
    for( int b = 0; b < 3; ++b )
    {
        results[b].resize( sourceResolutions.size() );
        for( size_t level = 0; level < sourceResolutions.size(); ++level )
        {
            const int sourceN = sourceResolutions[level];
            const double h    = M_PI / ( 2.0 * sourceN );
            CHECK_ERR( run_convergence_level( generate_cs_mesh, sourceN, sourceN + 2, h, results[b][level], 0.0,
                                              bases[b] ) );
        }
    }

    std::cout << "\n[mimetic-basis] basis src tgt edgeFluxL2Rel rotationFluxL2Rel divL2Rel maxProjection "
                 "maxResidual unconstrained\n";
    for( int b = 0; b < 3; ++b )
        for( size_t level = 0; level < results[b].size(); ++level )
        {
            const LevelResult& r = results[b][level];
            std::cout << "[mimetic-basis] " << names[b] << " " << r.sourceN << " " << r.targetN << " "
                      << r.edgeFluxL2Rel << " " << r.rotationFluxL2Rel << " " << r.divL2Rel << " "
                      << r.maxProjection << " " << r.maxResidual << " " << r.unconstrainedCells << "\n";
        }
    for( int b = 0; b < 3; ++b )
        for( size_t level = 1; level < results[b].size(); ++level )
        {
            const LevelResult& coarse = results[b][level - 1];
            const LevelResult& fine   = results[b][level];
            const double logh         = std::log( coarse.h / fine.h );
            const double edgeRate     = std::log( coarse.edgeFluxL2Rel / fine.edgeFluxL2Rel ) / logh;
            const double rotationRate = std::log( coarse.rotationFluxL2Rel / fine.rotationFluxL2Rel ) / logh;
            const double divRate      = std::log( coarse.divL2Rel / fine.divL2Rel ) / logh;
            std::cout << "[mimetic-basis] " << names[b] << " " << coarse.sourceN << "->" << fine.sourceN
                      << " edgeFluxL2Rate=" << edgeRate << " rotationFluxL2Rate=" << rotationRate
                      << " divL2Rate=" << divRate << "\n";
            // Measured on this sweep: edge rates 1.89 to 2.00, rotation rates 1.36 to 1.93
            // (lowest at 3->4), divergence rates 1.86 to 1.95, for all three bases.
            CHECK( edgeRate > 1.5 );
            CHECK( rotationRate > 1.0 );
            CHECK( divRate > 1.5 );
        }
    // Measured: 5e-16 to 2.3e-15 for these two bases, 0.035 to 0.045 for the harmonic one.
    for( int b = 1; b < 3; ++b )
        for( size_t level = 0; level < results[b].size(); ++level )
            CHECK( results[b][level].maxProjection < 1.0e-12 );
    // Measured: conforming harmonic edge errors 0.9 percent below to 1.1 percent above the
    // harmonic ones, rotation errors 0.1 to 0.3 percent below.
    for( size_t level = 0; level < results[2].size(); ++level )
    {
        CHECK( results[2][level].edgeFluxL2Rel < 1.02 * results[0][level].edgeFluxL2Rel );
        CHECK( results[2][level].rotationFluxL2Rel < 1.02 * results[0][level].rotationFluxL2Rel );
    }
}

// The bit for bit option on one rank, on a whole and on a regional source mesh: the map is the
// projected one to round-off and meets the divergence constraint without the projection. The
// harmonic basis and coastline mode need the projection and must be refused.
void test_mimetic_bit_for_bit_option()
{
    CartVect center( 1.0, 0.6, 0.35 );
    center.normalize();
    const MimeticEdgeBasis bases[2] = { MIMETIC_WACHSPRESS_BASIS, MIMETIC_CONFORMING_HARMONIC_BASIS };
    for( int regional = 0; regional < 2; ++regional )
        for( int b = 0; b < 2; ++b )
        {
            Core core;
#ifdef MOAB_HAVE_MPI
            ParallelComm pcomm( &core, MPI_COMM_SELF );
            TempestRemapper remapper( &core, &pcomm );
#else
            TempestRemapper remapper( &core );
#endif
            remapper.meshValidate = true;
            CHECK_ERR( remapper.initialize() );
            Range srcCells, srcEdges, tgtCells, tgtEdges;
            CHECK_ERR( build_tagged_mesh( &core, &remapper, generate_cs_mesh, 6, Remapper::SourceMesh, srcCells,
                                          srcEdges, regional ? &center : NULL, 0.9 ) );
            CHECK_ERR( build_tagged_mesh( &core, &remapper, generate_cs_mesh, 8, Remapper::TargetMesh, tgtCells,
                                          tgtEdges ) );
            CHECK_ERR( remapper.ConstructCoveringSet( 1e-8, 1.0, 1.0, 0.1, false, true, 0, /*include_edges=*/true ) );
            TempestOnlineMap map( &remapper );
            CHECK_ERR( map.GenerateMimeticEdgeWeights( 1.0e-8, true, "GLOBAL_ID", "GLOBAL_ID", 0.0, false, bases[b] ) );
            const Eigen::MatrixXd projected( map.GetMimeticEdgeMap().matrix );
            CHECK_ERR( map.GenerateMimeticEdgeWeights( 1.0e-8, true, "GLOBAL_ID", "GLOBAL_ID", 0.0, false, bases[b],
                                                       /*bitForBit=*/true ) );
            CHECK( map.GetMimeticConstrainedCellCount() > 0 );
            const Eigen::MatrixXd raw( map.GetMimeticEdgeMap().matrix );
            const double difference = ( raw - projected ).cwiseAbs().maxCoeff();
            const double residual   = map.GetMimeticEdgeMap().diagnostics.max_conservation_residual;
            std::cout << "[mimetic-bfb] basis " << bases[b] << " regional " << regional << " difference " << difference
                      << " residual " << residual << "\n";
            CHECK( difference < 1.0e-12 );
            CHECK( residual < 1.0e-12 );
            CHECK_EQUAL( MB_FAILURE, map.GenerateMimeticEdgeWeights( 1.0e-8, true, "GLOBAL_ID", "GLOBAL_ID", 0.0, false,
                                                                     MIMETIC_HARMONIC_BASIS, true ) );
            CHECK_EQUAL( MB_FAILURE, map.GenerateMimeticEdgeWeights( 1.0e-8, true, "GLOBAL_ID", "GLOBAL_ID", 0.0, true,
                                                                     bases[b], true ) );
        }
}

// A source mesh that a strip of land divides, and target cells that reach over it. Each piece in a
// target cell counts, so the map must cover every source edge, which the advancing front does not.
// The hexagon source is also finer than its target, so target edges cross whole cells, where the
// Wachspress basis needs more than one quadrature interval.
void test_mimetic_bit_for_bit_divided_source()
{
    const MimeticEdgeBasis bases[2]   = { MIMETIC_WACHSPRESS_BASIS, MIMETIC_CONFORMING_HARMONIC_BASIS };
    const MeshGenerator generators[2] = { generate_cs_mesh, generate_icosahedral_dual_mesh };
    for( int g = 0; g < 2; ++g )
        for( int b = 0; b < 2; ++b )
        {
            const MeshGenerator divided = [&]( Mesh& mesh, int resolution ) {
                const int ierr = generators[g]( mesh, resolution );
                if( ierr ) return ierr;
                FaceVector kept;
                for( size_t f = 0; f < mesh.faces.size(); ++f )
                {
                    double height = 0.0;
                    for( size_t k = 0; k < mesh.faces[f].edges.size(); ++k )
                        height += mesh.nodes[mesh.faces[f][static_cast< int >( k )]].z / mesh.faces[f].edges.size();
                    if( std::fabs( height - 0.05 ) > 0.1 ) kept.push_back( mesh.faces[f] );
                }
                mesh.faces.swap( kept );
                mesh.edgemap.clear();
                mesh.revnodearray.clear();
                mesh.CalculateFaceAreas( false );
                return 0;
            };
            Core core;
#ifdef MOAB_HAVE_MPI
            ParallelComm pcomm( &core, MPI_COMM_SELF );
            TempestRemapper remapper( &core, &pcomm );
#else
            TempestRemapper remapper( &core );
#endif
            remapper.meshValidate = true;
            CHECK_ERR( remapper.initialize() );
            Range srcCells, srcEdges, tgtCells, tgtEdges;
            CHECK_ERR( build_tagged_mesh( &core, &remapper, divided, g == 0 ? 12 : 8, Remapper::SourceMesh, srcCells,
                                          srcEdges ) );
            CHECK_ERR( build_tagged_mesh( &core, &remapper, generate_cs_mesh, 3, Remapper::TargetMesh, tgtCells,
                                          tgtEdges ) );
            CHECK_ERR( remapper.ConstructCoveringSet( 1e-8, 1.0, 1.0, 0.1, false, true, 0, /*include_edges=*/true ) );
            TempestOnlineMap map( &remapper );
            CHECK_ERR( map.GenerateMimeticEdgeWeights( 1.0e-8, true, "GLOBAL_ID", "GLOBAL_ID", 0.0, false, bases[b],
                                                       /*bitForBit=*/true ) );
            const std::vector< double >& fractions = map.GetMimeticSourceEdgeFractions();
            const double least = *std::min_element( fractions.begin(), fractions.end() );
            const double residual = map.GetMimeticEdgeMap().diagnostics.max_conservation_residual;
            std::cout << "[mimetic-bfb] divided source " << g << " basis " << bases[b] << " least covered source edge "
                      << least << " constrained " << map.GetMimeticConstrainedCellCount() << " residual " << residual
                      << "\n";
            CHECK( least > 1.0 - 1.0e-9 );
            CHECK( residual < 1.0e-12 );
        }
}
