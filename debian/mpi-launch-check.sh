#!/bin/sh
# mpi-launch-check.sh FLAVOR
#
# Exit 0 if mpiexec.FLAVOR can start a 2-rank job of a program built with
# mpicc.FLAVOR, 1 if it cannot. Some MPICH builds (e.g. Ubuntu 24.04's 4.2.0,
# whose libmpich uses PMIx while its Hydra mpiexec speaks PMI-1) start every
# process as a singleton, which makes MOAB's multi-rank tests fail for reasons
# unrelated to MOAB.
set -u
flavor="$1"
dir="$(mktemp -d)"
trap 'rm -r "$dir"' EXIT
cat > "$dir/probe.c" <<'EOF'
#include <mpi.h>
#include <stdio.h>
int main( int argc, char** argv )
{
    int size;
    MPI_Init( &argc, &argv );
    MPI_Comm_size( MPI_COMM_WORLD, &size );
    printf( "%d\n", size );
    MPI_Finalize();
    return 0;
}
EOF
"mpicc.$flavor" "$dir/probe.c" -o "$dir/probe" || exit 1
sizes="$(timeout 60 "mpiexec.$flavor" -n 2 "$dir/probe" 2>/dev/null | sort -u)"
[ "$sizes" = "2" ]
