#!/bin/bash
# Usage: ./03_hits/diamond.sh <query.fasta> <target.fasta>
# DIAMOND v2.1.21 (./diamond), very-sensitive, test vs train; then format_diamond.py keeps the
# top-5 COGs per query -> 03_hits/results/top_hits_results_<query>_<target>.csv
set -euo pipefail

NUM_THREADS=64
QUERY=$1
TARGET=$2
QUERY_FILE=$(basename $QUERY)
TARGET_FILE=$(basename $TARGET)
QUERY_BASE=${QUERY_FILE%.*}
TARGET_BASE=${TARGET_FILE%.*}
DIAMOND_NAME=diamond_db_$TARGET_BASE
RESULT_TSV=results_"$QUERY_BASE"_"$TARGET_BASE".tsv
LOCAL_DIR=${SLURM_TMPDIR:-/tmp/$USER/$SLURM_JOB_ID}
OUTPUT_FORMAT=(qseqid sseqid pident length evalue bitscore)

mkdir -p $LOCAL_DIR

echo "Creating DIAMOND database $DIAMOND_NAME"
cp $TARGET $LOCAL_DIR/$TARGET_FILE
./diamond makedb --in $LOCAL_DIR/$TARGET_FILE -d $LOCAL_DIR/$DIAMOND_NAME

cp $QUERY $LOCAL_DIR/$QUERY_FILE

echo "Running DIAMOND blastp with QUERY=$QUERY_BASE and TARGET=$TARGET_BASE"

./diamond blastp -q $LOCAL_DIR/$QUERY_FILE -d $LOCAL_DIR/$DIAMOND_NAME \
    --very-sensitive \
    --evalue 10 \
    --max-target-seqs 1000 \
    --max-hsps 0 \
    --matrix BLOSUM62 \
    --masking seg \
    --comp-based-stats 0 \
    --outfmt 6 ${OUTPUT_FORMAT[@]} \
    --threads $NUM_THREADS \
    --tmpdir $LOCAL_DIR \
    -o $LOCAL_DIR/$RESULT_TSV

echo "Alignment calculation completed."

bash run_pbert.sh 03_hits/format_diamond.py $LOCAL_DIR/$RESULT_TSV ${OUTPUT_FORMAT[@]}

echo "DIAMOND run completed."
