#!/bin/bash
# node: xcnf
set -euo pipefail

VERSION=2.1.21
SENSITIVITY=very-sensitive
NUM_THREADS=64
QUERY=$1
TARGET=$2
IS_COG=$3
QUERY_FILE=$(basename $QUERY)
TARGET_FILE=$(basename $TARGET)
QUERY_BASE=${QUERY_FILE%.*}
TARGET_BASE=${TARGET_FILE%.*}
DIAMOND_NAME=diamond_db_$TARGET_BASE
RESULT_TSV=results_"$QUERY_BASE"_"$TARGET_BASE".tsv
CWD=$(pwd)
LOCAL_DIR=${SLURM_TMPDIR:-/tmp/$USER/$SLURM_JOB_ID}
OUTPUT_FORMAT=(qseqid sseqid pident length evalue bitscore)

echo "Base names: $QUERY_BASE $TARGET_BASE"

mkdir -p $LOCAL_DIR

echo "Creating DIAMOND database $DIAMOND_NAME"
cp $TARGET $LOCAL_DIR/$TARGET_FILE
./diamond makedb --in $LOCAL_DIR/$TARGET_FILE -d $LOCAL_DIR/$DIAMOND_NAME


cp $QUERY $LOCAL_DIR/$QUERY_FILE

echo "Running DIAMOND blastp with QUERY=$QUERY_BASE and TARGET=$TARGET_BASE"

OPTIONS=()

case $SENSITIVITY in
    fast)
        OPTIONS+=(--fast)
        ;;
    *)
        OPTIONS+=("--$SENSITIVITY")
        OPTIONS+=(--evalue 10)
        OPTIONS+=(--max-target-seqs 1000)
        OPTIONS+=(--max-hsps 0)
    esac

echo "Start calculating alignments: $SENSITIVITY"
echo "Options: ${OPTIONS[@]}"

./diamond blastp -q $LOCAL_DIR/$QUERY_FILE -d $LOCAL_DIR/$DIAMOND_NAME \
    "${OPTIONS[@]}" \
    --matrix BLOSUM62 \
    --masking seg \
    --comp-based-stats 0 \
    --outfmt 6 ${OUTPUT_FORMAT[@]} \
    --threads $NUM_THREADS \
    --tmpdir $LOCAL_DIR \
    -o $LOCAL_DIR/$RESULT_TSV 

echo "Alignment calculation completed."

bash run_pbert.sh models_analysis/format_diamond.py $LOCAL_DIR/$RESULT_TSV $IS_COG ${OUTPUT_FORMAT[@]}

echo "Formatting completed."

echo "DIAMOND run completed."