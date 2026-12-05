# To ensure each reference uniref 90 batch has roughly the same size as COG_24 training seqs
# 106 * 10^6 / 3709040 = ~28.6
NUM_SPLITS=30
ORIGINAL_FASTA='uniref90.fasta.gz'
SPLIT_FOLDER='splits_uniref90'

mkdir -p $SPLIT_FOLDER
./seqkit split -p $NUM_SPLITS -O $SPLIT_FOLDER $ORIGINAL_FASTA

pig -p 128 -9 $SPLIT_FOLDER/*.fasta
