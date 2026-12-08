#!/bin/bash
#SBATCH -p long
#SBATCH --constraint=xcnf
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 128
#SBATCH --mem=900G
#SBATCH -t 72:00:00
#SBATCH -o %j.log
#SBATCH -e %j.log

echo "Running on $(hostname)"
echo "Command: $@"

"$@"
