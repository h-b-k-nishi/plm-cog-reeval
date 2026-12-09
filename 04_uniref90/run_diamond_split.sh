#!/bin/bash
# Usage (from the repo root): ./04_uniref90/run_diamond_split.sh <chunk id 1..30>
# DIAMOND test.fasta vs one UniRef90 chunk -> extracted_top_hits/top_hits_results_test_uniref90.part_<id>.csv
# Only test proteins are used downstream, and each query's best identity is independent of the other queries.
set -euo pipefail

id=$1
target_file=$(printf "splits_uniref90/uniref90.part_%03d.fasta.gz" "$id")

./util/diamond.sh test.fasta "$target_file" 04_uniref90/extract.py
