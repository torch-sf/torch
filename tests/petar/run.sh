#!/bin/sh
### Snellius setup (default) ###
#SBATCH --job-name=petar_test
#SBATCH --nodes=1
#SBATCH --ntasks=63
#SBATCH --ntasks-per-node=63
#SBATCH --cpus-per-task=1
#SBATCH --partition=genoa
#SBATCH --time=4:00:00
#SBATCH --exclusive

### Trilium setup ###
##SBATCH --job-name=petar_test
##SBATCH --time=0-1:00:00
##SBATCH --array=1-1%1
##SBATCH --account=rrg-asills-ac
##SBATCH --output=nbody.out
##SBATCH --error=nbody.err
##SBATCH --nodes=1
##SBATCH --ntasks-per-node=192
##SBATCH --ntasks=192
##SBATCH --cpus-per-task=1
##SBATCH --partition=debug

SYSTEM="snellius"
TORCH_ENV="/path/to/torch.env"

. "$TORCH_ENV"
. "$TORCH_DIR/utils/mpi_setups.sh"

#===============================================================================
# Run the wind test
#===============================================================================
echo "System        : $SYSTEM"
echo "Torch path    : $TORCH_DIR"
echo "Job ID        : $SLURM_JOB_ID"
echo "Job name      : $SLURM_JOB_NAME"
echo "Nodes         : $SLURM_JOB_NODELIST"
echo "MPI tasks     : $SLURM_NTASKS"
echo "CPUs per task : $SLURM_CPUS_PER_TASK"
echo "Started at    : $(date)"
echo

# Create run directory setup
cd "$SLURM_SUBMIT_DIR"

ln -sf ${TORCH_DIR}/cool.dat
ln -sf ${TORCH_DIR}/src/flash/source/physics/materialProperties/Opacity/RadTrans/Semenov/opacity.inp
ln -sf ${TORCH_DIR}/src/flash/source/physics/materialProperties/Opacity/RadTrans/Semenov/kP_h2001.dat
ln -sf ${TORCH_DIR}/src/flash/source/physics/materialProperties/Opacity/RadTrans/Semenov/kR_h2001.dat

mkdir data_binary1au
mkdir data_binary55au
mkdir data_binary600au
mkdir data_cluster

cp $TORCH_DIR/torch_user.py .

# Make initial conditions file for petar test
python $TORCH_DIR/utils/ic-generator/turb-uniform.py -rho 0.1 -temp=100 -o nbody_ic

# Run simulation for binaries in regularization, direct N-body, and hybrid regimes of PeTar
cp $TORCH_DIR/tests/petar/flash.par.binary1au flash.par
$MPI_LAUNCHER $MPI_ARGS -n 1 python $TORCH_DIR/tests/petar/run_binary1au.py

cp $TORCH_DIR/tests/petar/flash.par.binary55au flash.par
$MPI_LAUNCHER $MPI_ARGS -n 1 python $TORCH_DIR/tests/petar/run_binary55au.py

cp $TORCH_DIR/tests/petar/flash.par.binary600au flash.par
$MPI_LAUNCHER $MPI_ARGS -n 1 python $TORCH_DIR/tests/petar/run_binary600au.py

# Run simulation for 1000 body star cluster
cp $TORCH_DIR/tests/petar/flash.par.cluster flash.par
$MPI_LAUNCHER $MPI_ARGS -n 1 python $TORCH_DIR/tests/petar/run_cluster.py

# Run tests, including plot generation 
python $TORCH_DIR/tests/petar/test_petar.py ./ --plot 

echo
echo "Finished at $(date)"
