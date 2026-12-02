#!/bin/bash -l
# Submit from this directory:  sbatch run_negishi.sh pbx_1mm_1.75kms.i
#SBATCH -A alta
#SBATCH -p cpu
#SBATCH -q normal
#SBATCH -t 02-00:00:00
#SBATCH -N 1
#SBATCH -n 128

INPUT=${1:-pbx_1mm_1.75kms.i}
ML_DIR=${ML_DIR:-/depot/aamp/data/gonz1075/moose-torch/ml}

ml purge
unset CPATH          # system OpenMPI headers break the MPICH PETSc
ml conda
conda activate moose
mpiexec -n $SLURM_NTASKS $ML_DIR/ml-opt -i $INPUT
