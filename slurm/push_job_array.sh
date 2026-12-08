#!/bin/bash
#SBATCH -p long
#SBATCH --constraint=xcnf
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 128
#SBATCH --ntasks-per-node=1
#SBATCH --mem=0
#SBATCH -t 72:00:00
#SBATCH -o %A_%a.log
#SBATCH -e %A_%a.log
#SBATCH --array=1-30%2

echo "Running on $(hostname)"
echo "Command: $@"

srun "$@" ${SLURM_ARRAY_TASK_ID}
