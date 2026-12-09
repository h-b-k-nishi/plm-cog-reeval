"""Usage (from the repo root): python 02_embeddings/merge_embeddings.py

Concatenates every *<EMBEDDINGS_NPZ_SUFFIX> chunk in the repo root into MERGED_EMBEDDINGS_NPZ.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from util.const import EMBEDDINGS_NPZ_SUFFIX, MERGED_EMBEDDINGS_NPZ  # noqa: E402


def main() -> None:
    chunks = sorted(p for p in Path('.').glob(f'*{EMBEDDINGS_NPZ_SUFFIX}') if p.name != MERGED_EMBEDDINGS_NPZ)
    assert chunks, f"no *{EMBEDDINGS_NPZ_SUFFIX} files in the repo root"
    embeddings, protein_ids = [], []
    for file in chunks:
        print(f"Loading embeddings from {file}...")
        data = np.load(file)
        embeddings.append(data['embeddings'])
        protein_ids.append(data['protein_ids'])

    embeddings = np.concatenate(embeddings, axis=0)
    protein_ids = np.concatenate(protein_ids, axis=0)
    print(f"Total embeddings shape: {embeddings.shape}")
    np.savez(MERGED_EMBEDDINGS_NPZ, protein_ids=protein_ids, embeddings=embeddings)
    print(f"Merged embeddings saved to {MERGED_EMBEDDINGS_NPZ}.")


if __name__ == '__main__':
    main()
