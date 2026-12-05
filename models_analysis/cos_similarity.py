from Bio import SeqIO
import pandas as pd
import numpy as np
from settings import (
    OUT_CSV_TEMPLATE,
    NUM_TOP_UNIQUE_HITS,
    QSEQID,
    COG_ID,
    SIMILARITY
)
import torch
import torch.nn.functional as F
from initialize import initialize_data

assert torch.cuda.is_available(), 'CUDA is not available. Please run on a machine with a GPU.'

QUERY_BLOCK_SIZE = 2 ** 8
output_csv = OUT_CSV_TEMPLATE(method="cosine_similarity")

print("Initializing data...")

train_embeddings, train_protein_id, train_cog_id, test_embeddings, test_protein_id, test_cog_id, class_labels = initialize_data()

print("Calculating maximum topk distributions...")

K = 0
cnt_cog_ids = {}
for cog_id in train_cog_id:
    cnt_cog_ids[cog_id] = cnt_cog_ids.get(cog_id, 0) + 1
sorted_cnts = sorted(cnt_cog_ids.values(), reverse=True)
for i, cnt in enumerate(sorted_cnts):
    if i < NUM_TOP_UNIQUE_HITS:
        K += cnt
    else:
        break

print(f"Maximum topk distribution count (K): {K}")

print("Starting similarity computation...")

with torch.no_grad():
    train_embeddings = torch.from_numpy(np.array(train_embeddings)).cuda()
    train_embeddings = F.normalize(train_embeddings, p=2, dim=1)

records = []

for i in range(0, len(test_embeddings), QUERY_BLOCK_SIZE):
    end_i = min(i + QUERY_BLOCK_SIZE, len(test_embeddings))
    with torch.no_grad():
        query_block_embeddings = torch.from_numpy(np.array(test_embeddings[i:end_i])).cuda()
        query_block_embeddings = F.normalize(query_block_embeddings, p=2, dim=1)
    query_block_protein_ids = test_protein_id[i:end_i]

    print(f'Processing query block {i // QUERY_BLOCK_SIZE + 1} out of {(len(test_embeddings) + QUERY_BLOCK_SIZE - 1) // QUERY_BLOCK_SIZE}...')

    with torch.no_grad():
        similarity_matrix = query_block_embeddings @ train_embeddings.T
        topk_values, topk_indices = torch.topk(similarity_matrix, K, dim=1)
        topk_values = topk_values.cpu().numpy()
        topk_indices = topk_indices.cpu().numpy()
    
    print(f'Finished computing similarities for query block {i // QUERY_BLOCK_SIZE + 1}. Now selecting top unique hits...')
    
    topk_cog_ids = np.array(train_cog_id)[topk_indices]
    topk_cog_ids = topk_cog_ids.astype(str)
    topk_dedup_indices = [[] for _ in range(end_i - i)]
    for j in range(end_i - i):
        seen_cog_ids = set()
        first_cog_id = topk_cog_ids[j][0]
        seen_cog_ids.add(first_cog_id)
        topk_dedup_indices[j].append(0)
        for idx in range(1, K):
            cog_id = topk_cog_ids[j][idx]
            if first_cog_id == cog_id:
                continue
            if cog_id not in seen_cog_ids:
                seen_cog_ids.add(cog_id)
                topk_dedup_indices[j].append(idx)
            if len(seen_cog_ids) >= NUM_TOP_UNIQUE_HITS:
                break
        assert len(topk_dedup_indices[j]) >= NUM_TOP_UNIQUE_HITS, f"Less than {NUM_TOP_UNIQUE_HITS} unique hits found for query index {j} in block {i // QUERY_BLOCK_SIZE + 1}."
    topk_dedup_indices = np.array(topk_dedup_indices)
    topk_dedup_values = np.take_along_axis(topk_values, topk_dedup_indices, axis=1)
    topk_dedup_cog_ids = np.take_along_axis(topk_cog_ids, topk_dedup_indices, axis=1)
    assert topk_dedup_values.shape[1] == NUM_TOP_UNIQUE_HITS, f"Expected {NUM_TOP_UNIQUE_HITS} unique hits, but got {topk_dedup_values.shape[1]}."

    records.append(
        pd.DataFrame({
            QSEQID: np.repeat(query_block_protein_ids, NUM_TOP_UNIQUE_HITS),
            COG_ID: topk_dedup_cog_ids.flatten(),
            SIMILARITY: topk_dedup_values.flatten()
        })
    )

    print(f'Finished processing query block {i // QUERY_BLOCK_SIZE + 1}.')

df = pd.concat(records, ignore_index=True)
df.to_csv(output_csv, index=False)

print(f'Similarity hits saved to {output_csv}.')