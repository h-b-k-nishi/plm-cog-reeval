import sys
import pandas as pd
from pathlib import Path

CUTOFF_LENGTH = 100
EXTRACT_FOLDER = 'extracted_top_hits/'
Path(EXTRACT_FOLDER).mkdir(parents=True, exist_ok=True)
tsv_name = sys.argv[1]
csv_name = f"{EXTRACT_FOLDER}top_hits_{Path(tsv_name).name.replace('.tsv', '.csv')}"

df = pd.read_csv(tsv_name, sep='\t', header=None, names=sys.argv[2:])

print(f"Processing {tsv_name}, saving to {csv_name}")
print(f"Dataframe shape: {df.shape}")

def get_top_hit(df):
    filtered_df = df[df['length'] >= CUTOFF_LENGTH]
    top_identities = filtered_df[['qseqid', 'pident']].groupby('qseqid', as_index=False)['pident'].max()
    return top_identities


get_top_hit(df).to_csv(csv_name)