"""Usage: format_diamond.py <diamond.tsv> <column names...>

Keeps alignments of length >= 100, maps every subject to its COG and writes, per query,
the top NUM_TOP_UNIQUE_HITS COGs by best identity to <OUT_FOLDER>top_hits_<tsv name>.csv.
"""
import sys
from pathlib import Path
import pandas as pd
from settings import (
    COG_ID,
    NUM_TOP_UNIQUE_HITS,
    COG_MAPPINGS_DICT,
    OUT_FOLDER,
    QSEQID,
    SIMILARITY
)

CUTOFF_LENGTH = 100

tsv_name = sys.argv[1]
columns = sys.argv[2:]
output_csv = f"{OUT_FOLDER}top_hits_{Path(tsv_name).with_suffix('.csv').name}"

print(f"Processing {tsv_name}, saving to {output_csv}")


def get_top_hits(df):
    df = df[df['length'] >= CUTOFF_LENGTH].copy()
    df['cog_id'] = df['sseqid'].map(COG_MAPPINGS_DICT)
    assert df['cog_id'].notnull().all(), "Some sseqid values do not have corresponding COG IDs in the mapping."
    top_identity_per_family = df.groupby(['qseqid', 'cog_id'])['pident'].max().reset_index()
    top_identity_per_family = top_identity_per_family.sort_values(by='pident', ascending=False)
    return top_identity_per_family.groupby('qseqid', as_index=False).head(NUM_TOP_UNIQUE_HITS)


records = []

print(f"Loading DIAMOND results from {tsv_name}...")

for chunk in pd.read_csv(tsv_name, sep='\t', header=None, names=columns, chunksize=1000000):
    extracted_chunk = get_top_hits(chunk)
    records.append(extracted_chunk)
    print(f"Processed chunk with shape {chunk.shape}, extracted {extracted_chunk.shape} top hits.")

print(f"Concatenating results from {len(records)} chunks...")

top_identities = pd.concat(records, ignore_index=True)
top_identities = top_identities.rename(columns={'qseqid': QSEQID, 'cog_id': COG_ID, 'pident': SIMILARITY})
top_identities[[QSEQID, COG_ID, SIMILARITY]].to_csv(output_csv, index=False)

print(f"Saved top identities to {output_csv}.")
