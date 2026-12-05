import logging
import numpy as np
import pandas as pd
from Bio import SeqIO
from settings import (
    TRAIN_FASTA,
    TEST_FASTA,
    EMBEDDINGS_NPZ,
    COG_MAPPINGS_DICT
)

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)

def initialize_data():
    logger.info("Loading mappings...")

    mapping_dict = COG_MAPPINGS_DICT

    logger.info("Loading embeddings...")

    embedding_data = np.load(EMBEDDINGS_NPZ)

    embeddings = embedding_data['embeddings']
    protein_ids = embedding_data['protein_ids']

    embeddings_mapping_dict = {
        protein_id: idx
        for idx, protein_id in enumerate(protein_ids)
    }
    
    logger.info("Processing training data...")
    train_embeddings = []
    train_protein_id = []
    train_cog_id = []

    for record in SeqIO.parse(TRAIN_FASTA, 'fasta'):
        id = record.id
        assert id in mapping_dict, f"Protein ID {id} in training set not found in mapping."
        assert id in embeddings_mapping_dict, f"Protein ID {id} in training set not found in embeddings."
        cog_id = mapping_dict[id]
        train_embeddings.append(embeddings[embeddings_mapping_dict[id]])
        train_protein_id.append(id)
        train_cog_id.append(cog_id)
    
    logger.info(f"Processed training data: {len(train_embeddings)} sequences.")

    logger.info("Processing test data...")
    test_embeddings = []
    test_protein_id = []
    test_cog_id = []

    for record in SeqIO.parse(TEST_FASTA, 'fasta'):
        id = record.id
        assert id in mapping_dict, f"Protein ID {id} in test set not found in mapping."
        assert id in embeddings_mapping_dict, f"Protein ID {id} in test set not found in embeddings."
        cog_id = mapping_dict[id]
        test_embeddings.append(embeddings[embeddings_mapping_dict[id]])
        test_protein_id.append(id)
        test_cog_id.append(cog_id)
    
    logger.info(f"Processed test data: {len(test_embeddings)} sequences.")

    train_x = np.vstack(train_embeddings)  # type: np.ndarray
    test_x = np.vstack(test_embeddings)   # type: np.ndarray

    logger.info("Conversion completed!")

    class_labels = sorted(set(train_cog_id))

    logger.info(f"Unique COG classes in training data: {len(class_labels)}")

    return train_x, train_protein_id, train_cog_id, test_x, test_protein_id, test_cog_id, class_labels