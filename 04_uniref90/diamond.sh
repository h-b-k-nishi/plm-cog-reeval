#!/bin/bash
# node: xcnf
set -euo pipefail

VERSION=2.1.21
SENSITIVITY=ultra-sensitive
NUM_THREADS=64
QUERY=$1
TARGET=$2
QUERY_FILE=$(basename $QUERY)
TARGET_FILE=$(basename $TARGET)
QUERY_BASE=${QUERY_FILE%.*}
TARGET_BASE=${TARGET_FILE%.*}
DIAMOND_NAME=diamond_db_"$QUERY_BASE"_$TARGET_BASE
EXTRACTED_CSV=results_extracted_"$QUERY_BASE"_$TARGET_BASE.csv
RESULT_TSV=results_"$QUERY_BASE"_"$TARGET_BASE".tsv
CWD=$(pwd)
LOCAL_DIR=${SLURM_TMPDIR:-/tmp/$USER/$SLURM_JOB_ID}

echo "Base names: $QUERY_BASE $TARGET_BASE"

mkdir -p $LOCAL_DIR

if [ ! -f "$DIAMOND_NAME.dmnd" ]; then
  echo "Creating DIAMOND database $DIAMOND_NAME"
  cp $TARGET $LOCAL_DIR/$TARGET_FILE
  ./diamond makedb --in $LOCAL_DIR/$TARGET_FILE -d $LOCAL_DIR/$DIAMOND_NAME
#  cp $LOCAL_DIR/$DIAMOND_NAME.dmnd $DIAMOND_NAME.dmnd
else
  echo "DIAMOND database $DIAMOND_NAME already exists. Skipping database creation."
  cp $DIAMOND_NAME.dmnd $LOCAL_DIR/$DIAMOND_NAME.dmnd
fi

cp $QUERY $LOCAL_DIR/$QUERY_FILE

echo "Running DIAMOND blastp with QUERY=$QUERY_BASE and TARGET=$TARGET_BASE"

OPTIONS=()

case $SENSITIVITY in
    fast)
        OPTIONS+=(--fast)
        ;;
    very-sensitive)
        OPTIONS+=(--very-sensitive)
        OPTIONS+=(--evalue 10)
        OPTIONS+=(--max-target-seqs 1000)
        OPTIONS+=(--max-hsps 0)
        ;;
    ultra-sensitive)
        OPTIONS+=(--very-sensitive)
        OPTIONS+=(--evalue 10)
        OPTIONS+=(--max-target-seqs 1000)
        OPTIONS+=(--max-hsps 0)
        ;;
    *)
        echo "Unknown sensitivity level: $SENSITIVITY"
        exit 1
        ;;
    esac

echo "Start calculating alignments: $SENSITIVITY"
echo "Options: ${OPTIONS[@]}"

./diamond blastp -q $LOCAL_DIR/$QUERY_FILE -d $LOCAL_DIR/$DIAMOND_NAME \
    "${OPTIONS[@]}" \
    --matrix BLOSUM62 \
    --masking seg \
    --comp-based-stats 0 \
    --outfmt 6 qseqid sseqid pident length evalue bitscore \
    --threads $NUM_THREADS \
    --tmpdir $LOCAL_DIR \
    -o $LOCAL_DIR/$RESULT_TSV 

echo "Alignment calculation completed."

bash run_pbert.sh 04_uniref90/extract.py $LOCAL_DIR/$RESULT_TSV qseqid sseqid pident length evalue bitscore

echo "Extraction completed."

echo "DIAMOND run completed."