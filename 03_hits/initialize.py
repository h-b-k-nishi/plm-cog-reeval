"""Loaders shared by cos_similarity.py and format_diamond.py (run from the repo root)."""
import logging
import sys
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
from Bio import SeqIO

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from util.const import COG_MAPPING_CSV, MERGED_EMBEDDINGS_NPZ, TEST_FASTA, TRAIN_FASTA  # noqa: E402

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)


def load_cog_mapping() -> Dict[str, str]:
    """protein_id -> cog_id (first COG for multi-domain proteins)."""
    df = pd.read_csv(COG_MAPPING_CSV, header=None, usecols=[2, 6], names=['protein_id', 'cog_id'])
    return df.groupby('protein_id')['cog_id'].first().to_dict()


def _subset(fasta: str, mapping: Dict[str, str], embeddings: np.ndarray,
            row_of: Dict[str, int]) -> Tuple[np.ndarray, List[str], List[str]]:
    rows, protein_ids, cog_ids = [], [], []
    for record in SeqIO.parse(fasta, 'fasta'):
        assert record.id in mapping, f"Protein ID {record.id} in {fasta} not found in mapping."
        assert record.id in row_of, f"Protein ID {record.id} in {fasta} not found in embeddings."
        rows.append(row_of[record.id])
        protein_ids.append(record.id)
        cog_ids.append(mapping[record.id])
    logger.info("Processed %s: %d sequences.", fasta, len(rows))
    return embeddings[rows], protein_ids, cog_ids


def initialize_data() -> Tuple[np.ndarray, List[str], List[str], np.ndarray, List[str], List[str], List[str]]:
    """Return train_x, train_ids, train_cogs, test_x, test_ids, test_cogs, class_labels."""
    logger.info("Loading mappings...")
    mapping = load_cog_mapping()
    logger.info("Loading embeddings...")
    data = np.load(MERGED_EMBEDDINGS_NPZ)
    embeddings, protein_ids = data['embeddings'], data['protein_ids']
    row_of = {pid: i for i, pid in enumerate(protein_ids)}

    train_x, train_ids, train_cogs = _subset(TRAIN_FASTA, mapping, embeddings, row_of)
    test_x, test_ids, test_cogs = _subset(TEST_FASTA, mapping, embeddings, row_of)
    class_labels = sorted(set(train_cogs))
    logger.info("Unique COG classes in training data: %d", len(class_labels))
    return train_x, train_ids, train_cogs, test_x, test_ids, test_cogs, class_labels
