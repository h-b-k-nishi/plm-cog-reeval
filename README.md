# Reproducing *Data Leakage and Evaluation Bias in Protein Function Prediction with Protein Language Models*

Minimal code to regenerate Tables 1–4 and Figure 1 of the manuscript (`v5-hibiki_2026.docx`).
The scripts are the originals as run on the NUS SoC SLURM cluster; the only edits are the folder
names inside hard-coded paths (see git history). Folders are numbered in run order. **Every command
below is run from the repo root** unless a `cd` is shown.

```
repro_repo/
├── fetch_data.sh                     download COG 2024 (+ diamond/seqkit binaries, UniRef90 2019_11)
├── run_pbert.sh, run_pbert-gpu.sh    conda-activate wrappers: `bash run_pbert.sh script.py args`
├── env/                              conda environments (requirement-*.yml)
├── slurm/                            sbatch wrappers used on the SoC cluster
├── 01_split/split.py                 COG 2024 -> train.fasta / test.fasta
├── 02_embeddings/
│   ├── extract_embeddings.py         ProteinBERT embeddings (padded to 1024)
│   └── merge_embeddings.py           concatenate per-file .npz into one
├── 03_hits/
│   ├── settings.py, initialize.py    shared constants / loaders
│   ├── cos_similarity.py             PLM: top-5 unique COGs by cosine similarity (GPU)
│   └── diamond.sh, format_diamond.py DIA: top-5 unique COGs by DIAMOND identity
├── 04_uniref90/
│   ├── split.sh                      uniref90.fasta.gz -> 30 chunks
│   ├── run_diamond_split.sh          one chunk: diamond.sh -> extract.py
│   ├── diamond.sh                    DIAMOND wrapper
│   └── extract.py                    best identity per query -> CSV
└── 05_tables_figure/reproduce_all.ipynb   hit tables -> Tables 1–4 + Figure 1
```

## 0. Environments

```bash
conda env create -f env/requirement-penv.yml       # .penv          CPU: split, embeddings, DIAMOND formatting
conda env create -f env/requirement-gpu.yml        # .penv-gpu      GPU: cos_similarity.py (needs CUDA)
conda env create -f env/requirement-notebook.yml   # .penv-notebook step 5
conda activate .penv     && pip install git+https://github.com/nadavbra/protein_bert.git   # pretrained weights download on first use
conda activate .penv-gpu && pip install git+https://github.com/nadavbra/protein_bert.git
```

`run_pbert.sh` / `run_pbert-gpu.sh` activate `.penv` / `.penv-gpu` and run `python -u "$@"`.
They contain the cluster's conda hook path and `module load cuda/11.0`; adjust for your machine.
The shell scripts stage data under `${SLURM_TMPDIR:-/tmp/$USER/$SLURM_JOB_ID}`; outside SLURM set
`export SLURM_TMPDIR=/tmp/$USER`. On SLURM, prefix long steps with `sbatch slurm/push_job.sh …`
(128 cores, 900 GB) or `sbatch slurm/push_gpu_job.sh …` (1 GPU) as noted per step.

## 1. Data

```bash
./fetch_data.sh --tools --uniref90      # drop --uniref90 to skip the ~tens-of-GB UniRef90 download
bash 04_uniref90/split.sh               # uniref90.fasta.gz -> splits_uniref90/uniref90.part_001..030.fasta.gz
cp COGorg24.faa.gz all.faa.gz           # query name used for the UniRef90 run (gives the archived file names)
```

| File | Source | Place at |
|---|---|---|
| `COGorg24.faa.gz`, `cog-24.cog.csv`, `cog-24.def.tab`, `cog-24.fun.tab` | https://ftp.ncbi.nlm.nih.gov/pub/COG/COG2024/data/ (md5-checked against its `checksum.txt`) | repo root; `cog-24.cog.csv` symlinked into `01_split/` and `03_hits/` |
| UniRef90 release 2019_11 (`uniref90.fasta.gz`) | https://ftp.uniprot.org/pub/databases/uniprot/previous_releases/release-2019_11/uniref/ | repo root, then `split.sh` |
| DIAMOND v2.1.21, seqkit | GitHub releases | `./diamond`, `./seqkit` |

`split.sh` ends with a `pig …` line (typo for pigz); it fails harmlessly after the split is done.

## 2. Train / test split

```bash
cd 01_split
bash ../run_pbert.sh split.py ../COGorg24.faa.gz   # writes train.fasta, test.fasta (+ multi_domain, long_single, short_single, unlabeled)
cd ..
cp 01_split/{train,test}.fasta .
```
Expected counts are in `01_split/split.log` (test set: 1,747,314 proteins).

## 3. ProteinBERT embeddings and PLM hits

```bash
sbatch slurm/push_job_extract.sh      # seqkit-splits train/test into 4 parts each and runs
                                    # run_pbert.sh 02_embeddings/extract_embeddings.py per part (2 nodes x 32 cores)
# single machine equivalent:  bash run_pbert.sh 02_embeddings/extract_embeddings.py train.fasta ; same for test.fasta
bash run_pbert.sh 02_embeddings/merge_embeddings.py .                  # -> merged_embeddings_shorter_than_1024_(-2).npz
mv "merged_embeddings_shorter_than_1024_(-2).npz" "augmented_embeddings_shorter_than_1024_(-2).npz"
mkdir -p results_model_analysis 03_hits/results
sbatch slurm/push_gpu_job.sh bash run_pbert-gpu.sh 03_hits/cos_similarity.py   # -> results_model_analysis/than_top_5_hits_cosine_similarity_train_test.csv
mv results_model_analysis/than_top_5_hits_cosine_similarity_train_test.csv \
   03_hits/results/top_5_hits_cosine_similarity_train_test.csv
```
(`settings.py` expects the embeddings under the name `augmented_…`; the `than_` prefix is what its
filename template produces. Both renames are file moves only.)

## 4. DIAMOND hits

**Test vs train (L_train and the DIA model)**

```bash
sbatch slurm/push_job.sh ./03_hits/diamond.sh test.fasta train.fasta cog
# = diamond blastp --very-sensitive --evalue 10 --max-target-seqs 1000 --max-hsps 0 --matrix BLOSUM62
#   --masking seg --comp-based-stats 0 --outfmt 6 qseqid sseqid pident length evalue bitscore
#   followed by: run_pbert.sh 03_hits/format_diamond.py results_test_train.tsv cog <columns>
mv results_model_analysis/top_hits_results_test_train.csv 03_hits/results/
```

**All COG proteins vs UniRef90 (L_pretrain)**

```bash
sbatch slurm/push_job_array.sh ./04_uniref90/run_diamond_split.sh all.faa.gz   # array 1-30, one chunk each
# each task: 04_uniref90/diamond.sh all.faa.gz splits_uniref90/uniref90.part_XXX.fasta.gz
#            -> run_pbert.sh 04_uniref90/extract.py  -> extracted_top_hits/top_hits_results_all.faa_uniref90.part_XXX.fasta.csv
mkdir -p 04_uniref90/diamond__all_with_uniref90_very_sensitive
mv extracted_top_hits/*.csv 04_uniref90/diamond__all_with_uniref90_very_sensitive/
```
`04_uniref90/diamond.sh` is labelled `SENSITIVITY=ultra-sensitive`, but that branch passes
`--very-sensitive` to DIAMOND, so the run is very-sensitive as stated in the manuscript.

## 5. Tables and figure

```bash
conda activate .penv-notebook
cd 05_tables_figure
jupyter nbconvert --to notebook --execute reproduce_all.ipynb --output reproduce_all.executed.ipynb
```
Writes `05_tables_figure/outputs/`:

| Manuscript | File |
|---|---|
| Table 1 | `table1_counts.csv` |
| Table 2 / Table 3 | `table2_hit1_plm_dia.csv` / `table3_hit3_plm_dia.csv` |
| Table 4 | `table4_hit1_by_length_twilight.csv` |
| Figure 1 | `figure_scatter_length_vs_similarity.png` |

## Known gaps (scripts are archived as-is)

- `01_split/split.py` uses `gzip.open` but has no `import gzip`; it fails as archived.
- `settings.py` and the shell scripts write to `results_model_analysis/`; the notebook reads
  `03_hits/results/`. The moves above bridge that.
- Tables and the figure were pasted into the `.docx` by hand; there is no build script for the document.
