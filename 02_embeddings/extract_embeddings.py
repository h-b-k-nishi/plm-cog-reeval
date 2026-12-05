import sys
from pathlib import Path
from proteinbert import load_pretrained_model
from Bio import SeqIO
from tensorflow import keras
import tensorflow as tf
import numpy as np

print(tf.__version__)
print(tf.test.is_built_with_cuda())
print(tf.config.list_physical_devices('GPU'))

NUM_TOP_HITS = 10
MAX_SEQ_LEN = 2 ** 10
FASTA = sys.argv[1]
OUT_NPZ = f'{Path(FASTA).name}embeddings_shorter_than_{MAX_SEQ_LEN}_(-2).npz'
GLOBAL_LAYER_NAME = 'global-merge2-norm-block6'
BATCH_SIZE_PREDICT = 2 ** 6

print(f"Starting embedding extraction for {FASTA}...")

protein_ids = []
seqs = []

for record in SeqIO.parse(FASTA, 'fasta'):
    protein_id = record.id
    if len(record.seq) > MAX_SEQ_LEN - 2: # accounting for special tokens
        continue
    protein_ids.append(protein_id)
    seqs.append(str(record.seq))

print(f'Number of sequences processed: {len(seqs)}')

pretrained_model_generator, input_encoder = load_pretrained_model()

print("Pretrained model loaded.")

model = pretrained_model_generator.create_model(MAX_SEQ_LEN)
layer = model.get_layer(GLOBAL_LAYER_NAME)
extracted_model = keras.models.Model(inputs=model.inputs, outputs=layer.output)

print("Model for embedding extraction created.")

encoded_x = input_encoder.encode_X(seqs, MAX_SEQ_LEN)

print("Encoded sequences.")

embeddings = extracted_model.predict(encoded_x,
                                    #  batch_size=BATCH_SIZE_PREDICT,
                                     verbose=1)

print("Embeddings generated.")

np.savez(
    OUT_NPZ,
    protein_ids=np.array(protein_ids),
    embeddings=embeddings
)

print(f"Embeddings saved to {OUT_NPZ}.")