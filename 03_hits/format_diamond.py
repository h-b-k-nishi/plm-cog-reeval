"""Usage (from the repo root): python 03_hits/format_diamond.py <diamond.tsv> <column names...>

Keeps alignments of length >= MIN_SEQ_LEN, maps every subject to its COG and writes, per query,
the top NUM_TOP_UNIQUE_HITS COGs by best identity -> DIAMOND_HITS_CSV.
"""
import sys
from pathlib import Path
from typing import Dict, List

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from util.const import COG_ID, DIAMOND_HITS_CSV, MIN_SEQ_LEN, NUM_TOP_UNIQUE_HITS, QSEQID, SIMILARITY  # noqa: E402
from initialize import load_cog_mapping  # noqa: E402


def get_top_hits(df: pd.DataFrame, mapping: Dict[str, str]) -> pd.DataFrame:
    df = df[df['length'] >= MIN_SEQ_LEN].copy()
    df['cog_id'] = df['sseqid'].map(mapping)
    assert df['cog_id'].notnull().all(), "Some sseqid values do not have corresponding COG IDs in the mapping."
    best = df.groupby(['qseqid', 'cog_id'])['pident'].max().reset_index().sort_values('pident', ascending=False)
    return best.groupby('qseqid', as_index=False).head(NUM_TOP_UNIQUE_HITS)


def main(tsv_name: str, columns: List[str]) -> None:
    Path(DIAMOND_HITS_CSV).parent.mkdir(parents=True, exist_ok=True)
    mapping = load_cog_mapping()
    print(f"Processing {tsv_name}, saving to {DIAMOND_HITS_CSV}")
    records = []
    for chunk in pd.read_csv(tsv_name, sep='\t', header=None, names=columns, chunksize=1_000_000):
        records.append(get_top_hits(chunk, mapping))
        print(f"Processed chunk with shape {chunk.shape}, extracted {records[-1].shape} top hits.")

    top = pd.concat(records, ignore_index=True)
    top = top.rename(columns={'qseqid': QSEQID, 'cog_id': COG_ID, 'pident': SIMILARITY})
    top[[QSEQID, COG_ID, SIMILARITY]].to_csv(DIAMOND_HITS_CSV, index=False)
    print(f"Saved top identities to {DIAMOND_HITS_CSV}.")


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2:])
