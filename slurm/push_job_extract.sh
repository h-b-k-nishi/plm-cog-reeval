#!/bin/bash
#SBATCH -p long
#SBATCH --constraint=xcnf
#SBATCH -N 2
#SBATCH -n 4
#SBATCH -c 32
#SBATCH --mem=0
#SBATCH -t 72:00:00
#SBATCH -o %j.log
#SBATCH -e %j.log

set -euo pipefail

echo "Running on nodes"
scontrol show hostnames "$SLURM_NODELIST"

NUM_SPLITS=4

for fasta in "train" "test"; do
	folder_name="splits_$fasta"
	mkdir -p $folder_name
	./seqkit split -p $NUM_SPLITS -O $folder_name "$fasta.fasta"
	for file in $folder_name/*; do
		base=$(basename $file)
		srun -n1 -N1 -c32 --exclusive -o "%j_${base}.log" -e "%j_${base}.log" bash util/run_pbert.sh 02_embeddings/extract_embeddings.py $file &
	done
	wait
done

