#ifndef MOAB_MIGRATE_PARTITION_METHOD_H
#define MOAB_MIGRATE_PARTITION_METHOD_H

#ifndef MOAB_FORTRAN_INTERFACE
/** \file MigratePartitionMethod.h
 * \brief Partitioning methods used when a mesh is migrated (sent) from one group of tasks to another,
 * see iMOAB_SendMesh.
 *
 * This header is the single definition of enum MOAB_PARTITION_METHOD for C, C++ and Fortran: the
 * enumerators are listed once, below, and expand to a C enum, or, when the header is included from a
 * preprocessed Fortran source that defines MOAB_FORTRAN_INTERFACE (see iMOABF.F90), to an
 * interoperable Fortran enum, bind(c). Keep comments inside C-only blocks like this one, so the
 * Fortran expansion contains no C syntax.
 *
 * Enumerators:
 *  - MOAB_PARTITION_TRIVIAL: contiguous blocks of the sender cells, balanced by count. Always available.
 *  - MOAB_PARTITION_ZOLTAN_GRAPH: Zoltan graph (hypergraph, PHG) partition of the cell adjacency graph.
 *  - MOAB_PARTITION_ZOLTAN_RCB: Zoltan geometric (RCB) partition of the cell centers.
 *  - MOAB_PARTITION_ZOLTAN_RCB_GNOMONIC: Zoltan RCB partition of the cell centers, in the gnomonic
 *    projection plane.
 *  - MOAB_PARTITION_ZOLTAN_RCB_GNOMONIC_STORE_CUTS: as MOAB_PARTITION_ZOLTAN_RCB_GNOMONIC; the RCB cuts are
 *    also serialized and stored on the root of the receiver group (the coupler root), to be reused for
 *    other components.
 *  - MOAB_PARTITION_ZOLTAN_RCB_GNOMONIC_RESTORE_CUTS: reuse the RCB cuts stored by a previous
 *    MOAB_PARTITION_ZOLTAN_RCB_GNOMONIC_STORE_CUTS migration (call iMOAB_RetrieveZBuffer first).
 *
 * Without Zoltan, the Zoltan methods fall back to MOAB_PARTITION_TRIVIAL in iMOAB_SendMesh, so the same
 * workflows (including the store/restore sequence) run unchanged.
 */
#define MOAB_ENUM_BEGIN( name ) enum name {
#define MOAB_ENUMERATOR( name, value ) name = value
#define MOAB_ENUM_NEXT ,
#define MOAB_ENUM_END( name ) };
#else
#define MOAB_ENUM_BEGIN( name ) enum, bind( c )
#define MOAB_ENUMERATOR( name, value ) enumerator :: name = value
#define MOAB_ENUM_NEXT
#define MOAB_ENUM_END( name ) end enum
#endif

MOAB_ENUM_BEGIN( MOAB_PARTITION_METHOD )
MOAB_ENUMERATOR( MOAB_PARTITION_TRIVIAL, 0 ) MOAB_ENUM_NEXT
MOAB_ENUMERATOR( MOAB_PARTITION_ZOLTAN_GRAPH, 1 ) MOAB_ENUM_NEXT
MOAB_ENUMERATOR( MOAB_PARTITION_ZOLTAN_RCB, 2 ) MOAB_ENUM_NEXT
MOAB_ENUMERATOR( MOAB_PARTITION_ZOLTAN_RCB_GNOMONIC, 3 ) MOAB_ENUM_NEXT
MOAB_ENUMERATOR( MOAB_PARTITION_ZOLTAN_RCB_GNOMONIC_STORE_CUTS, 4 ) MOAB_ENUM_NEXT
MOAB_ENUMERATOR( MOAB_PARTITION_ZOLTAN_RCB_GNOMONIC_RESTORE_CUTS, 5 )
MOAB_ENUM_END( MOAB_PARTITION_METHOD )

#undef MOAB_ENUM_BEGIN
#undef MOAB_ENUMERATOR
#undef MOAB_ENUM_NEXT
#undef MOAB_ENUM_END

#endif
