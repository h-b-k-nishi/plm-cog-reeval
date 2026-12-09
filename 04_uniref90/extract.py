"""Usage (from the repo root): python 04_uniref90/extract.py <diamond.tsv> <column names...>

Keeps alignments of length >= MIN_SEQ_LEN and writes the best identity per query
-> EXTRACTED_FOLDER/top_hits_<tsv name>.csv
"""
import logging
import sys
from pathlib import Path
from typing import List

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from util.const import EXTRACTED_FOLDER, MIN_SEQ_LEN
from util.log import setup_logging

logger = logging.getLogger(__name__)


def main(tsv_name: str, columns: List[str]) -> None:
    setup_logging(f'extract.{Path(tsv_name).stem}')
    Path(EXTRACTED_FOLDER).mkdir(parents=True, exist_ok=True)
    csv_name = f"{EXTRACTED_FOLDER}/top_hits_{Path(tsv_name).with_suffix('.csv').name}"
    df = pd.read_csv(tsv_name, sep='\t', header=None, names=columns)
    logger.info(f"Processing {tsv_name} (shape {df.shape}), saving to {csv_name}")
    df = df[df['length'] >= MIN_SEQ_LEN]
    df[['qseqid', 'pident']].groupby('qseqid', as_index=False)['pident'].max().to_csv(csv_name)


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2:])
