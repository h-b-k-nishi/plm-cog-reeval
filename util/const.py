"""Constants shared by every pipeline script and the notebook.

All scripts run from the repo root; file names below are relative to it.
"""

# ------------------------------------------------------------------ inputs (fetch_data.sh)
COG_FASTA = 'COGorg24.faa.gz'
COG_MAPPING_CSV = 'cog-24.cog.csv'
UNIREF_FASTA = 'uniref90.fasta.gz'
UNIREF_SPLIT_FOLDER = 'splits_uniref90'
NUM_UNIREF_SPLITS = 30

# ------------------------------------------------------------------ 01_split
SEED = 1234567890
TEST_PROPORTION = 1 / 3
MAX_SEQ_LEN = 2 ** 10 - 2   # ProteinBERT input length minus the two special tokens
MIN_SEQ_LEN = 100           # also the minimum DIAMOND alignment length kept in 03/04
CUTOFF_NUM_MEMBERS = 100    # a family needs >= this many eligible proteins to be used
TRAIN_FASTA = 'train.fasta'
TEST_FASTA = 'test.fasta'

# ------------------------------------------------------------------ 02_embeddings
EMBEDDINGS_NPZ_SUFFIX = f'embeddings_shorter_than_{MAX_SEQ_LEN + 2}_(-2).npz'   # <fasta name> + suffix
MERGED_EMBEDDINGS_NPZ = f'merged_{EMBEDDINGS_NPZ_SUFFIX}'

# ------------------------------------------------------------------ 03_hits
NUM_TOP_UNIQUE_HITS = 5
HITS_FOLDER = '03_hits/results'
COS_HITS_CSV = f'{HITS_FOLDER}/top_{NUM_TOP_UNIQUE_HITS}_hits_cosine_similarity_train_test.csv'
DIAMOND_HITS_CSV = f'{HITS_FOLDER}/top_hits_results_test_train.csv'
QSEQID = 'qseqid'
COG_ID = 'cog_id'
SIMILARITY = 'similarity'

# ------------------------------------------------------------------ 04_uniref90
EXTRACTED_FOLDER = 'extracted_top_hits'
UNIREF_HITS_FOLDER = '04_uniref90/diamond__all_with_uniref90_very_sensitive'
