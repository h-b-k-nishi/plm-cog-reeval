"""Usage (from the repo root): python 03_hits/cos_similarity.py   (needs a CUDA GPU)

For every test protein, the NUM_TOP_UNIQUE_HITS most similar training families by ProteinBERT
cosine similarity (best member per family) -> COS_HITS_CSV.
"""
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn.functional as F

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from util.const import COG_ID, COS_HITS_CSV, NUM_TOP_UNIQUE_HITS, QSEQID, SIMILARITY
from util.log import setup_logging
from initialize import initialize_data

logger = logging.getLogger(__name__)

QUERY_BLOCK_SIZE = 2 ** 8


def max_topk(train_cog_id) -> int:
    """Hits to request so that the top NUM_TOP_UNIQUE_HITS largest families cannot fill them alone."""
    counts = pd.Series(train_cog_id).value_counts()
    return int(counts.iloc[:NUM_TOP_UNIQUE_HITS].sum())


def top_unique_indices(topk_cog_ids: np.ndarray) -> np.ndarray:
    """Per query row, the column indices of the first NUM_TOP_UNIQUE_HITS distinct COGs."""
    out = []
    for row in topk_cog_ids:
        seen, keep = set(), []
        for idx, cog_id in enumerate(row):
            if cog_id not in seen:
                seen.add(cog_id)
                keep.append(idx)
                if len(keep) == NUM_TOP_UNIQUE_HITS:
                    break
        assert len(keep) == NUM_TOP_UNIQUE_HITS, f"fewer than {NUM_TOP_UNIQUE_HITS} unique hits in a row"
        out.append(keep)
    return np.array(out)


def main() -> None:
    setup_logging('cos_similarity')
    assert torch.cuda.is_available(), 'CUDA is not available. Please run on a machine with a GPU.'
    Path(COS_HITS_CSV).parent.mkdir(parents=True, exist_ok=True)

    logger.info("Initializing data...")
    train_x, _, train_cog_id, test_x, test_protein_id, _ = initialize_data()
    k = max_topk(train_cog_id)
    logger.info(f"Maximum topk distribution count (K): {k}")
    train_cog_id = np.array(train_cog_id).astype(str)

    with torch.no_grad():
        train_emb = F.normalize(torch.from_numpy(np.asarray(train_x)).cuda(), p=2, dim=1)

    records = []
    n_blocks = (len(test_x) + QUERY_BLOCK_SIZE - 1) // QUERY_BLOCK_SIZE
    for b, i in enumerate(range(0, len(test_x), QUERY_BLOCK_SIZE), 1):
        end_i = min(i + QUERY_BLOCK_SIZE, len(test_x))
        logger.info(f'Processing query block {b} out of {n_blocks}...')
        with torch.no_grad():
            query = F.normalize(torch.from_numpy(np.asarray(test_x[i:end_i])).cuda(), p=2, dim=1)
            topk_values, topk_indices = torch.topk(query @ train_emb.T, k, dim=1)
            topk_values, topk_indices = topk_values.cpu().numpy(), topk_indices.cpu().numpy()

        topk_cog_ids = train_cog_id[topk_indices]
        keep = top_unique_indices(topk_cog_ids)
        records.append(pd.DataFrame({
            QSEQID: np.repeat(test_protein_id[i:end_i], NUM_TOP_UNIQUE_HITS),
            COG_ID: np.take_along_axis(topk_cog_ids, keep, axis=1).flatten(),
            SIMILARITY: np.take_along_axis(topk_values, keep, axis=1).flatten(),
        }))

    pd.concat(records, ignore_index=True).to_csv(COS_HITS_CSV, index=False)
    logger.info(f'Similarity hits saved to {COS_HITS_CSV}.')


if __name__ == '__main__':
    main()
