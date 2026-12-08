#!/bin/bash

source ~/.bashrc
eval "$(/home/e/e1430681/anaconda3/urop/bin/conda shell.bash hook)"
conda activate .penv-gpu
module purge
module load cuda/11.0
echo $LD_LIBRARY_PATH
python -u "$@" 
