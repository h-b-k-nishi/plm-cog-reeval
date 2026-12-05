import sys
from typing import Dict, List
import pandas as pd
from Bio import SeqIO, SeqRecord
from sklearn.model_selection import train_test_split

SEED = 1234567890
TEST_PROPORTION = 1 / 3
_BATCH_SIZE = 1000
MAX_SEQ_LEN = 2 ** 10 - 2 # accounting for special tokens
MIN_SEQ_LEN = 100 # same for the diamond analysis cutoff
# At least 100 members for a family to be included in the dataset
CUTOFF_NUM_MEMBERS = 100
MAPPINGS_CSV = 'cog-24.cog.csv'
ALL_FASTA = sys.argv[1]

if __name__ == "__main__":
    mappings_df = pd.read_csv(MAPPINGS_CSV, header=None, names=[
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

    available_proteins = set([record.id for record in SeqIO.parse(ALL_FASTA, "fasta")])

    print(f"The number of available proteins with sequences: {len(available_proteins)}")

    unique_records = mappings_df[['protein_id', 'cog_id']].drop_duplicates()

    counts = unique_records['protein_id'].value_counts()
    single_domain_proteins = unique_records[unique_records['protein_id'].map(counts) == 1]
    multi_domain_proteins = unique_records[unique_records['protein_id'].map(counts) > 1]

    long_proteins_list = []
    short_proteins_list = []

    with gzip.open(ALL_FASTA, 'rt') as stream:
        for record in SeqIO.parse(stream, "fasta"):
            if len(record.seq) > MAX_SEQ_LEN:
                long_proteins_list.append(record.id)
            elif len(record.seq) < MIN_SEQ_LEN:
                short_proteins_list.append(record.id)

    long_proteins_set = set(long_proteins_list)
    short_proteins_set = set(short_proteins_list)

    medium_single_proteins = single_domain_proteins[(~single_domain_proteins['protein_id'].isin(long_proteins_set)) & (~single_domain_proteins['protein_id'].isin(short_proteins_set))]
    long_single_proteins = single_domain_proteins[single_domain_proteins['protein_id'].isin(long_proteins_set)]
    short_single_proteins = single_domain_proteins[single_domain_proteins['protein_id'].isin(short_proteins_set)]

    eligible_families = medium_single_proteins['cog_id'].value_counts().loc[lambda counts: counts >= CUTOFF_NUM_MEMBERS].index
    eligible_single_proteins = medium_single_proteins[medium_single_proteins['cog_id'].isin(eligible_families)]

    print(f"Total single-domain proteins: {len(single_domain_proteins)}")
    print(f"Total multi-domain proteins: {len(multi_domain_proteins['protein_id'].unique())}")
    print(f"Total eligible proteins: {len(eligible_single_proteins)}")
    print(f"Total long proteins: {len(long_single_proteins)}")
    print(f"Total short proteins: {len(short_single_proteins)}")
    print(f"Total medium proteins: {len(medium_single_proteins)}")
    print(f"Total familes: {len(mappings_df['cog_id'].unique())}")
    print(f"Total eligible families: {len(eligible_families)}")

    train_set, test_set = train_test_split(
        eligible_single_proteins,
        test_size=TEST_PROPORTION,
        random_state=SEED,
        stratify=eligible_single_proteins['cog_id']
    )

    train_ids = set(train_set['protein_id'].values)
    test_ids = set(test_set['protein_id'].values)
    multi_domain_ids = set(multi_domain_proteins['protein_id'].values)
    long_ids = set(long_single_proteins['protein_id'].values)
    short_ids = set(short_single_proteins['protein_id'].values)

    print(f"Train set: {len(train_ids)} proteins, {train_set['cog_id'].nunique()} families")
    print(f"Test set: {len(test_ids)} proteins, {test_set['cog_id'].nunique()} families")
    print(f"Multi-domain set: {len(multi_domain_ids)} proteins")
    print(f"Long single-domain set: {len(long_ids)} proteins")
    print(f"Short single-domain set: {len(short_ids)} proteins")

    def append(records_dict: Dict[str, List[SeqRecord.SeqRecord]] , record: SeqRecord.SeqRecord, subset: str):
        records_dict[subset].append(record)
        if len(records_dict[subset]) >= _BATCH_SIZE:
            with open(f'{subset}.fasta', 'a') as out_f:
                SeqIO.write(records_dict[subset], out_f, 'fasta')
            records_dict[subset].clear()
        return

    records_dict = {'train': [], 'test': [], 'multi_domain': [], 'unlabeled': [], 'long_single': [], 'short_single': []}

    for key in records_dict.keys():
        try:
            import os
            os.remove(f'{key}.fasta')
        except FileNotFoundError:
            pass

    with gzip.open('../COGorg24.faa.gz', 'rt') as stream:
        for record in SeqIO.parse(stream, "fasta"):
            if record.id in train_ids:
                append(records_dict, record, 'train')
            elif record.id in test_ids:
                append(records_dict, record, 'test')
            elif record.id in multi_domain_ids:
                append(records_dict, record, 'multi_domain')
            elif record.id in long_ids:
                append(records_dict, record, 'long_single')
            elif record.id in short_ids:
                append(records_dict, record, 'short_single')
            else:
                append(records_dict, record, 'unlabeled')
    
    for key, records in records_dict.items():
        if records:
            with open(f'{key}.fasta', 'a') as out_f:
                SeqIO.write(records, out_f, 'fasta')