#!/bin/bash

source ~/.bashrc
conda activate .penv-gpu
module purge
module load cuda/11.0
echo $LD_LIBRARY_PATH
python -u "$@" 
