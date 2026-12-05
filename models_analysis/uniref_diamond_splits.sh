#!/bin/bash

set -euo pipefail

query_file=$1
id=$2
target_file=$(printf "uniref90.part_%03d.fasta.gz" $id)
folder="splits_uniref90"

./models_analysis/diamond.sh $query_file $folder/$target_file "non-cog"

