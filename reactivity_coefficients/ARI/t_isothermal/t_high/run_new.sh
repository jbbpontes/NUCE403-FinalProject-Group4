#!/bin/bash
#SBATCH --account=open
#SBATCH --partition=standard
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=10:00:00
#SBATCH --job-name=openmc-run
#SBATCH --output=openmc-run.%j.out

source /storage/home/jxd6218/miniforge/etc/profile.d/conda.sh
conda activate openmc-env

export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

openmc
