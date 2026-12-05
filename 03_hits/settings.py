from pathlib import Path

import pandas as pd

NUM_TOP_UNIQUE_HITS = 5

TRAIN_FASTA = 'train.fasta'
TEST_FASTA = 'test.fasta'
EMBEDDINGS_NPZ = 'merged_embeddings_shorter_than_1024_(-2).npz'   # written by 02_embeddings/merge_embeddings.py
COG_MAPPING_CSV = 'cog-24.cog.csv'
OUT_FOLDER = '03_hits/results/'                                    # read by 05_tables_figure/reproduce_all.ipynb
Path(OUT_FOLDER).mkdir(parents=True, exist_ok=True)


def OUT_CSV_TEMPLATE(method):
    return f"{OUT_FOLDER}top_{NUM_TOP_UNIQUE_HITS}_hits_{method}_{TRAIN_FASTA.split('.')[0]}_{TEST_FASTA.split('.')[0]}.csv"


COG_MAPPING_DF = pd.read_csv(COG_MAPPING_CSV, header=None, usecols=[2, 6], names=['protein_id', 'cog_id'])
COG_MAPPINGS_DICT = COG_MAPPING_DF.groupby('protein_id')['cog_id'].first().to_dict()

QSEQID = 'qseqid'
COG_ID = 'cog_id'
SIMILARITY = 'similarity'
