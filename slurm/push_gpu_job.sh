#!/bin/bash
#SBATCH -p gpu-long
#SBATCH --constraint=xgpi
#SBATCH --gpus=h100-47:1
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 32
#SBATCH --mem=100G
#SBATCH -t 72:00:00
#SBATCH -o %j.log
#SBATCH -e %j.log

echo "Running on $(hostname) at $SLURM_JOB_NODELIST"
echo "Command: $@"

"$@"
