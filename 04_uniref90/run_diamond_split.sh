#!/bin/bash
# Usage (from the repo root): ./04_uniref90/run_diamond_split.sh <chunk id 1..30>
# DIAMOND COGorg24.faa.gz vs one UniRef90 chunk -> extracted_top_hits/top_hits_results_COGorg24_uniref90.part_<id>.csv
set -euo pipefail

id=$1
target_file=$(printf "splits_uniref90/uniref90.part_%03d.fasta.gz" "$id")

./util/diamond.sh COGorg24.faa.gz "$target_file" 04_uniref90/extract.py
