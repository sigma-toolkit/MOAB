/** \file MigratePartitionMethod.h
 * \brief Partitioning methods used when a mesh is migrated (sent) from one group of tasks to another,
 * see iMOAB_SendMesh. This header is C compatible, as it is part of the iMOAB interface.
 *
 * The values are part of the interface (C and Fortran callers pass them as integers);
 * keep them in sync with the named constants in iMOABF.F90.
 */

#ifndef MOAB_MIGRATE_PARTITION_METHOD_H
#define MOAB_MIGRATE_PARTITION_METHOD_H

/**
 * @brief Partitioning method for the receiver side of a mesh migration.
 */
enum MOAB_PARTITION_METHOD
{
    /** Trivial partition: contiguous blocks of the sender cells, balanced by count. */
    MOAB_PARTITION_TRIVIAL = 0,
    /** Zoltan graph (hypergraph, PHG) partition of the cell adjacency graph. */
    MOAB_PARTITION_ZOLTAN_GRAPH = 1,
    /** Zoltan geometric (RCB) partition of the cell centers. */
    MOAB_PARTITION_ZOLTAN_RCB = 2,
    /** Zoltan RCB partition of the cell centers, in the gnomonic projection plane. */
    MOAB_PARTITION_ZOLTAN_RCB_GNOMONIC = 3,
    /** As MOAB_PARTITION_ZOLTAN_RCB_GNOMONIC; the RCB cuts are also serialized and stored on the root of
     *  the receiver group (the coupler root), so they can be reused for other components. */
    MOAB_PARTITION_ZOLTAN_RCB_GNOMONIC_STORE_CUTS = 4,
    /** Reuse RCB cuts stored by a previous MOAB_PARTITION_ZOLTAN_RCB_GNOMONIC_STORE_CUTS migration
     *  (call iMOAB_RetrieveZBuffer first); the cells are assigned to the parts of the restored cuts. */
    MOAB_PARTITION_ZOLTAN_RCB_GNOMONIC_RESTORE_CUTS = 5
};

#endif /* MOAB_MIGRATE_PARTITION_METHOD_H */
