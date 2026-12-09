"""Usage (from the repo root): python 02_embeddings/extract_embeddings.py <sequences.fasta>

Writes EMBEDDINGS_NPZ.format(<fasta name>) (protein_ids, embeddings) to the repo root:
ProteinBERT global embeddings, every sequence padded to MAX_SEQ_LEN + 2 tokens.
The input is train.fasta / test.fasta (or a seqkit chunk of them), already length-filtered by split.py.
"""
import logging
import sys
from pathlib import Path

import numpy as np
from Bio import SeqIO
from proteinbert import load_pretrained_model
from tensorflow import keras

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from util.const import EMBEDDINGS_NPZ, MAX_SEQ_LEN
from util.log import setup_logging

logger = logging.getLogger(__name__)

GLOBAL_LAYER_NAME = 'global-merge2-norm-block6'


def main(fasta: str) -> None:
    setup_logging(f'extract_embeddings.{Path(fasta).name}')
    out_npz = EMBEDDINGS_NPZ.format(Path(fasta).name)
    logger.info(f"Starting embedding extraction for {fasta}...")

    records = list(SeqIO.parse(fasta, 'fasta'))
    protein_ids = [r.id for r in records]
    seqs = [str(r.seq) for r in records]
    assert all(len(s) <= MAX_SEQ_LEN for s in seqs), f"{fasta} contains sequences longer than {MAX_SEQ_LEN}"
    logger.info(f'Number of sequences processed: {len(seqs)}')

    pretrained_model_generator, input_encoder = load_pretrained_model()
    model = pretrained_model_generator.create_model(MAX_SEQ_LEN + 2)
    extracted_model = keras.models.Model(inputs=model.inputs, outputs=model.get_layer(GLOBAL_LAYER_NAME).output)
    logger.info("Model for embedding extraction created.")

    encoded_x = input_encoder.encode_X(seqs, MAX_SEQ_LEN + 2)
    embeddings = extracted_model.predict(encoded_x, verbose=1)

    np.savez(out_npz, protein_ids=np.array(protein_ids), embeddings=embeddings)
    logger.info(f"Embeddings saved to {out_npz}.")


if __name__ == '__main__':
    main(sys.argv[1])
