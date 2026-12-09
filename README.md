# Data Leakage and Evaluation Bias in Protein Function Prediction with Protein Language Models

Code to reproduce Tables 1–4 and Figure 1. Run every command from the repo root.
Use the sbatch shell scripts if you can use Slurm.

```
fetch_data.sh                          data download
util/const.py                          every file name and cutoff; imported by all scripts and the notebook
util/run_pbert.sh, run_pbert-gpu.sh    conda wrappers: bash util/run_pbert.sh script.py args
util/diamond.sh                        DIAMOND very-sensitive query vs target + post-processing script
env/                                   conda environments
slurm/                                 sbatch wrappers
01_split/split.py                      COG 2024 -> train.fasta / test.fasta
02_embeddings/extract_embeddings.py    ProteinBERT embeddings
02_embeddings/merge_embeddings.py      merge per-chunk .npz
03_hits/cos_similarity.py              PLM top-5 COGs per test protein
03_hits/format_diamond.py              DIAMOND top-5 COGs per test protein
04_uniref90/split.sh                   UniRef90 -> 30 chunks
04_uniref90/run_diamond_split.sh       DIAMOND vs one chunk -> best identity per protein
05_tables_figure/reproduce_all.ipynb   Tables 1–4, Figure 1
```

## Without Slurm

```bash
export SLURM_TMPDIR=/tmp/$USER

# 0. environments
conda env create -f env/requirement-penv.yml       # .penv          steps 1-4 (CPU)
conda env create -f env/requirement-gpu.yml        # .penv-gpu      cos_similarity.py (CUDA)
conda env create -f env/requirement-notebook.yml   # .penv-notebook step 5
conda run -n .penv pip install --no-deps git+https://github.com/nadavbra/protein_bert.git@83198c9

# 1. data
./fetch_data.sh --tools --uniref90   # COG 2024 (NCBI FTP, md5-checked), ./diamond v2.1.21, ./seqkit, UniRef90 2019_11
bash 04_uniref90/split.sh            # -> splits_uniref90/uniref90.part_001..030.fasta.gz

# 2. train / test split
bash util/run_pbert.sh 01_split/split.py                           # -> train.fasta, test.fasta; expected counts: 01_split/split.log

# 3. ProteinBERT embeddings and PLM hits
bash util/run_pbert.sh 02_embeddings/extract_embeddings.py train.fasta
bash util/run_pbert.sh 02_embeddings/extract_embeddings.py test.fasta
bash util/run_pbert.sh 02_embeddings/merge_embeddings.py           # -> merged_embeddings_shorter_than_1024_(-2).npz
bash util/run_pbert-gpu.sh 03_hits/cos_similarity.py               # -> 03_hits/results/top_5_hits_cosine_similarity_train_test.csv

# 4. DIAMOND hits
./util/diamond.sh test.fasta train.fasta 03_hits/format_diamond.py # -> 03_hits/results/top_hits_results_test_train.csv
for i in $(seq 1 30); do ./04_uniref90/run_diamond_split.sh $i; done   # -> extracted_top_hits/*.csv
mkdir -p 04_uniref90/diamond__test_with_uniref90_very_sensitive
mv extracted_top_hits/*.csv 04_uniref90/diamond__test_with_uniref90_very_sensitive/

# 5. tables and figure
cd 05_tables_figure
conda run -n .penv-notebook jupyter nbconvert --to notebook --execute reproduce_all.ipynb --output reproduce_all.executed.ipynb
```

## With Slurm

Submit each line after the previous job has finished.

```bash
# 0. environments
sbatch --wrap "conda env create -f env/requirement-penv.yml"
sbatch --wrap "conda env create -f env/requirement-gpu.yml"
sbatch --wrap "conda env create -f env/requirement-notebook.yml"
sbatch --wrap "conda run -n .penv pip install --no-deps git+https://github.com/nadavbra/protein_bert.git@83198c9"

# 1. data
./fetch_data.sh --tools --uniref90
sbatch slurm/push_job.sh bash 04_uniref90/split.sh

# 2. train / test split
sbatch slurm/push_job.sh bash util/run_pbert.sh 01_split/split.py

# 3. ProteinBERT embeddings and PLM hits
sbatch slurm/push_job_extract.sh                                   # 4 chunks per fasta, 2 nodes
sbatch slurm/push_job.sh bash util/run_pbert.sh 02_embeddings/merge_embeddings.py
sbatch slurm/push_gpu_job.sh bash util/run_pbert-gpu.sh 03_hits/cos_similarity.py

# 4. DIAMOND hits
sbatch slurm/push_job.sh ./util/diamond.sh test.fasta train.fasta 03_hits/format_diamond.py
sbatch slurm/push_job_array.sh ./04_uniref90/run_diamond_split.sh  # array 1-30
mkdir -p 04_uniref90/diamond__test_with_uniref90_very_sensitive
mv extracted_top_hits/*.csv 04_uniref90/diamond__test_with_uniref90_very_sensitive/

# 5. tables and figure
sbatch slurm/push_job.sh bash -c "cd 05_tables_figure && conda run -n .penv-notebook jupyter nbconvert --to notebook --execute reproduce_all.ipynb --output reproduce_all.executed.ipynb"
```

| Manuscript | `05_tables_figure/outputs/` |
|---|---|
| Table 1 | `table1_counts.csv` |
| Table 2, Table 3 | `table2_hit1_plm_dia.csv`, `table3_hit3_plm_dia.csv` |
| Table 4 | `table4_hit1_by_length_twilight.csv` |
| Figure 1 | `figure_length_vs_similarity.png`, `figure_caption.txt` |
