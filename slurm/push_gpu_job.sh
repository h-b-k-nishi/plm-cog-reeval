#!/bin/bash
#SBATCH -p gpu-long
# cos_similarity.py holds the 3.49M x 512 train embeddings on the GPU (6.7 GiB) and
# F.normalize doubles that, so a >= 40 GB card is required; the xgpd nodes (11.7 GiB) OOM.
#SBATCH --constraint=xgph
#SBATCH --gpus=a100-80:1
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
