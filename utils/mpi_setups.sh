#!/bin/sh
# This script includes MPI setups for different systems. 
# Used by run.sh

case "$SYSTEM" in
    default)
        MPI_LAUNCHER="mpirun"
        MPI_ARGS=""
        ;;
    snellius)
        MPI_LAUNCHER="mpirun"
        MPI_ARGS="--mca orte_base_help_aggregate 0"
        ;;
    trillium)
        MPI_LAUNCHER="mpiexec"
        export UCX_LOG_LEVEL=FATAL
        ulimit -s unlimited
        export OMP_STACKSIZE=128M
        export OMP_NUM_THREADS=1
        export UCX_TLS=^ud
        MPI_ARGS="-x UCX_TLS"
        
        ;;
    *)
        echo "Unknown system: $SYSTEM"
        exit 1
        ;;
esac
