// Downstream consumer of an installed MOAB. It includes every public MOAB
// header that pulls in a third-party library the install was built with
// (MPI, Zoltan, METIS, TempestRemap -> NetCDF/Eigen), instantiates those
// classes, and writes + re-reads a mesh in the native format. Compiling it
// proves the consumption interface (moab.make, MOABConfig.cmake, MOAB.pc)
// exposes all needed include dirs and definitions; linking and running it
// proves the link dependencies are complete.
#include "moab/Core.hpp"
#include "moab/MOABConfig.h"
#ifdef MOAB_HAVE_MPI
#include "moab_mpi.h"
#include "moab/ParallelComm.hpp"
#endif
#ifdef MOAB_HAVE_ZOLTAN
#include "moab/ZoltanPartitioner.hpp"
#endif
#ifdef MOAB_HAVE_METIS
#include "moab/MetisPartitioner.hpp"
#endif
#ifdef MOAB_HAVE_TEMPESTREMAP
#include "moab/earthsystem/remapping/TempestRemapper.hpp"
#include "moab/earthsystem/remapping/TempestOnlineMap.hpp"
#endif
#include <cstdio>
#include <string>

using namespace moab;

#define CHK( x, m )                                    \
    do                                                 \
    {                                                  \
        if( MB_SUCCESS != ( x ) )                      \
        {                                              \
            std::fprintf( stderr, "FAILED: %s\n", m ); \
            return 1;                                  \
        }                                              \
    } while( 0 )

int main( int argc, char** argv )
{
#ifdef MOAB_HAVE_MPI
    MPI_Init( &argc, &argv );
#endif
    std::string used = "core";
    {
        Core mb;
#ifdef MOAB_HAVE_MPI
        ParallelComm pcomm( &mb, MPI_COMM_WORLD );
        used += " mpi";
#endif
#ifdef MOAB_HAVE_ZOLTAN
#ifdef MOAB_HAVE_MPI
        ZoltanPartitioner zp( &mb, &pcomm );
#else
        ZoltanPartitioner zp( &mb );
#endif
        used += " zoltan";
#endif
#ifdef MOAB_HAVE_METIS
        MetisPartitioner mp( &mb );
        used += " metis";
#endif
#ifdef MOAB_HAVE_TEMPESTREMAP
#ifdef MOAB_HAVE_MPI
        TempestRemapper remapper( &mb, &pcomm );
#else
        TempestRemapper remapper( &mb );
#endif
        CHK( remapper.initialize(), "TempestRemapper::initialize" );
        used += " tempestremap";
#endif
        double c[24] = { 0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0, 0, 0, 1, 1, 0, 1, 1, 1, 1, 0, 1, 1 };
        Range verts;
        CHK( mb.create_vertices( c, 8, verts ), "create_vertices" );
        EntityHandle conn[8];
        int i = 0;
        for( Range::iterator it = verts.begin(); it != verts.end(); ++it )
            conn[i++] = *it;
        EntityHandle hex;
        CHK( mb.create_element( MBHEX, conn, 8, hex ), "create_element" );
#ifdef MOAB_HAVE_HDF5
        std::string fn = "consumer.h5m";
        used += " hdf5";
#else
        std::string fn = "consumer.vtk";
#endif
        CHK( mb.write_file( fn.c_str() ), "write_file" );
#ifdef MOAB_HAVE_NETCDF
        CHK( mb.write_file( "consumer.exo" ), "write_file(exo)" );
        used += " netcdf";
#endif
        Core mb2;
        CHK( mb2.load_file( fn.c_str() ), "load_file" );
        int n = 0;
        CHK( mb2.get_number_entities_by_type( 0, MBHEX, n ), "count" );
        if( n != 1 )
        {
            std::fprintf( stderr, "FAILED: expected 1 hex, got %d\n", n );
            return 1;
        }
    }
    std::printf( "CONSUMER_OK [%s]\n", used.c_str() );
#ifdef MOAB_HAVE_MPI
    MPI_Finalize();
#endif
    return 0;
}
