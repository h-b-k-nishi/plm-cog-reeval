"""Usage (from the repo root): python 01_split/split.py

Reads COGorg24.faa.gz and cog-24.cog.csv and writes train.fasta / test.fasta to the repo root.
Eligible proteins are single-domain, MIN_SEQ_LEN..MAX_SEQ_LEN residues long, and belong to a
family with at least CUTOFF_NUM_MEMBERS such proteins; they are split 2:1 stratified by family.
Expected counts: 01_split/split.log.
"""
import gzip
import os
import sys
from pathlib import Path
from typing import Dict, List, Set

import pandas as pd
from Bio import SeqIO, SeqRecord
from sklearn.model_selection import train_test_split

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from util.const import (  # noqa: E402
    COG_FASTA, COG_MAPPING_CSV, CUTOFF_NUM_MEMBERS, MAX_SEQ_LEN, MIN_SEQ_LEN, SEED,
    TEST_FASTA, TEST_PROPORTION, TRAIN_FASTA,
)

_BATCH_SIZE = 1000


def medium_protein_ids(fasta_gz: str) -> Set[str]:
    """Ids of proteins with MIN_SEQ_LEN <= length <= MAX_SEQ_LEN."""
    with gzip.open(fasta_gz, 'rt') as stream:
        return {r.id for r in SeqIO.parse(stream, 'fasta') if MIN_SEQ_LEN <= len(r.seq) <= MAX_SEQ_LEN}


def write_subsets(fasta_gz: str, subsets: Dict[str, Set[str]]) -> None:
    """Stream fasta_gz once and append each record to the file of the subset containing its id."""
    buffers: Dict[str, List[SeqRecord.SeqRecord]] = {name: [] for name in subsets}

    def flush(name: str) -> None:
        with open(name, 'a') as out_f:
            SeqIO.write(buffers[name], out_f, 'fasta')
        buffers[name].clear()

    for name in subsets:
        if os.path.exists(name):
            os.remove(name)
    with gzip.open(fasta_gz, 'rt') as stream:
        for record in SeqIO.parse(stream, 'fasta'):
            for name, ids in subsets.items():
                if record.id in ids:
                    buffers[name].append(record)
                    if len(buffers[name]) >= _BATCH_SIZE:
                        flush(name)
                    break
    for name in subsets:
        if buffers[name]:
            flush(name)


def main() -> None:
    mappings_df = pd.read_csv(COG_MAPPING_CSV, header=None, usecols=[2, 6], names=['protein_id', 'cog_id'])
    unique_records = mappings_df.drop_duplicates()
    counts = unique_records['protein_id'].value_counts()
    single_domain = unique_records[unique_records['protein_id'].map(counts) == 1]
    multi_domain = unique_records[unique_records['protein_id'].map(counts) > 1]

    medium_single = single_domain[single_domain['protein_id'].isin(medium_protein_ids(COG_FASTA))]
    eligible_families = medium_single['cog_id'].value_counts().loc[lambda c: c >= CUTOFF_NUM_MEMBERS].index
    eligible = medium_single[medium_single['cog_id'].isin(eligible_families)]

    print(f"Total single-domain proteins: {len(single_domain)}")
    print(f"Total multi-domain proteins: {multi_domain['protein_id'].nunique()}")
    print(f"Total eligible proteins: {len(eligible)}")
    print(f"Total medium proteins: {len(medium_single)}")
    print(f"Total familes: {mappings_df['cog_id'].nunique()}")
    print(f"Total eligible families: {len(eligible_families)}")

    train_set, test_set = train_test_split(
        eligible, test_size=TEST_PROPORTION, random_state=SEED, stratify=eligible['cog_id']
    )
    train_ids = set(train_set['protein_id'])
    test_ids = set(test_set['protein_id'])
    print(f"Train set: {len(train_ids)} proteins, {train_set['cog_id'].nunique()} families")
    print(f"Test set: {len(test_ids)} proteins, {test_set['cog_id'].nunique()} families")

    write_subsets(COG_FASTA, {TRAIN_FASTA: train_ids, TEST_FASTA: test_ids})


if __name__ == '__main__':
    main()
