from curses.ascii import isalpha

import pandas as pd

NUM_TOP_UNIQUE_HITS = 5

SEED = 11393
NUM_THREADS = 64
LEN_PBERT_EMBEDDINGS = 512
TRAIN_FASTA = 'train.fasta'
TEST_FASTA = 'test.fasta'
EMBEDDINGS_NPZ = f'augmented_embeddings_shorter_than_1024_(-2).npz'
TYPE = next(filter(lambda x: x.isalpha(), reversed(EMBEDDINGS_NPZ.split('.')[-2].split('_'))), None)
COG_MAPPING_CSV = 'cog-24.cog.csv'
OUT_FOLDER = 'results_model_analysis/'
def OUT_CSV_TEMPLATE(method):
    return f"{OUT_FOLDER}/{TYPE}_top_{NUM_TOP_UNIQUE_HITS}_hits_{method}_{TRAIN_FASTA.split('.')[0]}_{TEST_FASTA.split('.')[0]}.csv"
def OUT_CSV_MULTI_TEMPLATE(method):
    return f"{OUT_FOLDER}/{TYPE}_multi_{method}_{TRAIN_FASTA.split('.')[0]}_{TEST_FASTA.split('.')[0]}.csv"
def OUT_NPZ_TEMPLATE(method):
    return f"{OUT_FOLDER}/{TYPE}_predictions_{method}_{TRAIN_FASTA.split('.')[0]}_{TEST_FASTA.split('.')[0]}.npz"
def OUT_NPZ_TEMPLATE_DETAIL(method):
    return f"{OUT_FOLDER}/{TYPE}_detail_{method}_{TRAIN_FASTA.split('.')[0]}_{TEST_FASTA.split('.')[0]}.npz"
def OUT_NPZ_TEMPLATE_SUPER_FAMILY(method):
    return f"{OUT_FOLDER}/{TYPE}_super_family_{method}_{TRAIN_FASTA.split('.')[0]}_{TEST_FASTA.split('.')[0]}.npz"
def OUT_NPZ_TEMPLATE_SPECIFICITY(method):
    return f"{OUT_FOLDER}/{TYPE}_specificity_{method}_{TRAIN_FASTA.split('.')[0]}_{TEST_FASTA.split('.')[0]}.npz"
COG_MAPPING_DF = pd.read_csv(COG_MAPPING_CSV, header=None, names=[
    "gene_id",
    "ncbi_assembly_id",
    "protein_id",
    "length",
    "cog_footprint_coordinates",
    "length_of_cog_footprint",
    "cog_id",
    "reserved",
    "cog_membership_class",
    "psi_blast_bit_score",
    "psi_blast_e_value",
    "cog_profile_length",
    "protein_footprint_coordinates"
])
COG_TO_FUNC = pd.read_csv('cog-24.def.tab', sep='\t', header=None, usecols=[0, 1], names=['cog_id', 'function'])
FUNC_TO_UMBRELLA = pd.read_csv('cog-24.fun.tab', sep='\t', header=None, usecols=[0, 1], names=['function', 'umbrella_category'])
FUNC_TO_UMBRELLA = FUNC_TO_UMBRELLA[FUNC_TO_UMBRELLA['umbrella_category'].str.len() == 1]
COG_TO_FUNC_DICT = COG_TO_FUNC.set_index('cog_id')['function'].to_dict()
FUNC_TO_UMBRELLA_DICT = FUNC_TO_UMBRELLA.set_index('function')['umbrella_category'].to_dict()
COG_MAPPINGS_DICT = COG_MAPPING_DF.groupby('protein_id')['cog_id'].first().to_dict()

QSEQID = 'qseqid'
COG_ID = 'cog_id'
SIMILARITY = 'similarity'