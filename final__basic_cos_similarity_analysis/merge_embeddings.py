import sys
from pathlib import Path
import numpy as np

MAX_SEQ_LEN = 2 ** 10
IN_FOLDER = sys.argv[1]
OUT_NPZ = f'merged_embeddings_shorter_than_{MAX_SEQ_LEN}_(-2).npz'

embeddings = []
protein_ids = []

for file in Path(IN_FOLDER).glob('*.npz'):
    print(f"Loading embeddings from {file}...")
    embedding_data = np.load(file)
    assert 'embeddings' in embedding_data, f"'embeddings' key not found in {file}"
    assert 'protein_ids' in embedding_data, f"'protein_ids' key not found in {file}"
    embeddings.append(embedding_data['embeddings'])
    protein_ids.append(embedding_data['protein_ids'])

embeddings = np.concatenate(embeddings, axis=0)
protein_ids = np.concatenate(protein_ids, axis=0)

print(f"Total embeddings shape: {embeddings.shape}")

np.savez(
    OUT_NPZ,
    protein_ids=protein_ids,
    embeddings=embeddings
)