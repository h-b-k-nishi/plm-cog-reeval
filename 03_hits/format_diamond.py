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
is_cog = sys.argv[2].lower() == 'cog'
output_csv = f"{OUT_FOLDER}top_hits_{Path(tsv_name).with_suffix('.csv').name}"

print(f"Processing {tsv_name}, saving to {output_csv}")

def get_top_hits_cog(df):
    df = df[df['length'] >= CUTOFF_LENGTH].copy()
    df['cog_id'] = df['sseqid'].map(COG_MAPPINGS_DICT)
    assert df['cog_id'].notnull().all(), "Some sseqid values do not have corresponding COG IDs in the mapping."
    sorted_df = df.sort_values(by='pident', ascending=False)
    top_identity_per_family = sorted_df.groupby(['qseqid', 'cog_id'])['pident'].max().reset_index()
    top_identity_per_family = top_identity_per_family.sort_values(by='pident', ascending=False)
    top_identities = top_identity_per_family.groupby('qseqid', as_index=False).head(NUM_TOP_UNIQUE_HITS)
    return top_identities

def get_top_hits_non_cog(df):
    df = df[df['length'] >= CUTOFF_LENGTH].copy()
    sorted_df = df.sort_values(by='pident', ascending=False)
    top_identities = sorted_df.groupby('qseqid')['pident'].max().reset_index()
    return top_identities

records = []

print(f"Loading DIAMOND results from {tsv_name}...")

for chunk in pd.read_csv(tsv_name, sep='\t', header=None, names=sys.argv[3:], chunksize=1000000):
    if is_cog:
        extracted_chunk = get_top_hits_cog(chunk)
    else:
        extracted_chunk = get_top_hits_non_cog(chunk)
    records.append(extracted_chunk)
    print(f"Processed chunk with shape {chunk.shape}, extracted {extracted_chunk.shape} top hits.")

print(f"Concatenating results from {len(records)} chunks...")

top_identities = pd.concat(records, ignore_index=True)

top_identities[QSEQID] = top_identities['qseqid']
top_identities[COG_ID] = top_identities['cog_id']
top_identities[SIMILARITY] = top_identities['pident']
top_identities[[QSEQID, COG_ID, SIMILARITY]].to_csv(output_csv, index=False)

print(f"Saved top identities to {output_csv}.")
