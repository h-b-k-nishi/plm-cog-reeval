#!/bin/bash

source ~/.bashrc
eval "$(/home/e/e1430681/anaconda3/urop/bin/conda shell.bash hook)"
conda activate .penv

python -u "$@" 
