# Reproducing *Data Leakage and Evaluation Bias in Protein Function Prediction with Protein Language Models*

Minimal code to regenerate Tables 1–4 and Figure 1 of the manuscript (`v5-hibiki_2026.docx`).
All scripts are verbatim copies of the originals (unmodified); directory names are kept so that the
relative paths hard-coded in the scripts still resolve.

```
repro_repo/
├── final__train_test_split/split.py            COG 2024 -> train.fasta / test.fasta
├── final__basic_cos_similarity_analysis/
│   ├── extract_embeddings.py                   ProteinBERT embeddings (padded to 1024)
│   └── merge_embeddings.py                     concatenate per-file .npz into one
├── models_analysis/
│   ├── settings.py, initialize.py              shared constants / loaders
│   ├── cos_similarity.py                       PLM: top-5 unique COGs by cosine similarity
│   ├── diamond.sh, format_diamond.py           DIA: top-5 unique COGs by DIAMOND identity
│   └── uniref_diamond_splits.sh                DIAMOND vs one UniRef90 chunk
├── diamond.sh, extract.py                      DIAMOND vs UniRef90 -> best identity per protein
└── repro/reproduce_all.ipynb                   hit tables -> Tables 1–4 + Figure 1
```

## 0. Requirements

- DIAMOND v2.1.21 (`./diamond` binary in the repo root; scripts call it by that path)
- Python with `biopython pandas scikit-learn numpy`
- Step 2: TensorFlow + `protein-bert` (https://github.com/nadavbra/protein_bert; pretrained weights are downloaded on first call)
- Step 3: PyTorch with CUDA (`cos_similarity.py` asserts a GPU)
- Step 5 (notebook): Python 3.13, `pandas==3.0.0 numpy==2.4.1 biopython==1.86 matplotlib==3.10.8 seaborn==0.13.2 jupyter`

The shell scripts were written for SLURM: with `set -u` they need `SLURM_TMPDIR` set
(`export SLURM_TMPDIR=/tmp/$USER`).

## 1. Data

| File | Source | Place at |
|---|---|---|
| `COGorg24.faa.gz`, `cog-24.cog.csv`, `cog-24.def.tab`, `cog-24.fun.tab` | https://ftp.ncbi.nlm.nih.gov/pub/COG/COG2024/data/ (verify against `checksum.txt` there) | repo root; copy `cog-24.cog.csv` also into `final__train_test_split/` and `models_analysis/` |
| UniRef90 release 2019_11 (`uniref90.fasta.gz`) | https://ftp.uniprot.org/pub/databases/uniprot/previous_releases/release-2019_11/uniref/ | split into 30 gzipped chunks `splits_uniref90/uniref90.part_001.fasta.gz` … `part_030` |

## 2. Train / test split

```bash
cd final__train_test_split
python split.py ../COGorg24.faa.gz        # writes train.fasta, test.fasta (+ multi_domain, long_single, short_single, unlabeled)
cd ..
cp final__train_test_split/{train,test}.fasta .
```
Expected counts are in `final__train_test_split/split.log` (test set: 1,747,314 proteins).

## 3. ProteinBERT embeddings and PLM hits

```bash
cd final__basic_cos_similarity_analysis
python extract_embeddings.py ../train.fasta   # -> train.fastaembeddings_shorter_than_1024_(-2).npz
python extract_embeddings.py ../test.fasta    # -> test.fastaembeddings_shorter_than_1024_(-2).npz
python merge_embeddings.py .                  # -> merged_embeddings_shorter_than_1024_(-2).npz
mv "merged_embeddings_shorter_than_1024_(-2).npz" "../augmented_embeddings_shorter_than_1024_(-2).npz"
cd ..
mkdir -p results_model_analysis
python models_analysis/cos_similarity.py      # -> results_model_analysis/than_top_5_hits_cosine_similarity_train_test.csv
mkdir -p models_analysis/results
mv results_model_analysis/than_top_5_hits_cosine_similarity_train_test.csv \
   models_analysis/results/top_5_hits_cosine_similarity_train_test.csv
```
(`settings.py` expects the embeddings under the name `augmented_…`; the `than_` prefix is what its
filename template produces. Both renames are file moves only; no code is changed.)

## 4. DIAMOND hits

**Test vs train (L_train and the DIA model)**

```bash
./models_analysis/diamond.sh test.fasta train.fasta cog
# equivalent to: diamond blastp --very-sensitive --evalue 10 --max-target-seqs 1000 --max-hsps 0
#   --matrix BLOSUM62 --masking seg --comp-based-stats 0 --outfmt 6 qseqid sseqid pident length evalue bitscore
# then: python models_analysis/format_diamond.py results_test_train.tsv cog qseqid sseqid pident length evalue bitscore
mv results_model_analysis/top_hits_results_test_train.csv models_analysis/results/
```

**All COG proteins vs UniRef90 (L_pretrain)**

```bash
for i in $(seq 1 30); do ./models_analysis/uniref_diamond_splits.sh COGorg24.faa.gz $i; done
# then, per chunk: python extract.py results_<query>_uniref90.part_XXX.fasta.tsv qseqid sseqid pident length evalue bitscore
mkdir -p final__basic_cos_similarity_analysis/diamond__all_with_uniref90_very_sensitive
mv extracted_top_hits/*.csv final__basic_cos_similarity_analysis/diamond__all_with_uniref90_very_sensitive/
```

## 5. Tables and figure

```bash
cd repro
jupyter nbconvert --to notebook --execute reproduce_all.ipynb --output reproduce_all.executed.ipynb
```
Writes `repro/outputs/`:

| Manuscript | File |
|---|---|
| Table 1 | `table1_counts.csv` |
| Table 2 / Table 3 | `table2_hit1_plm_dia.csv` / `table3_hit3_plm_dia.csv` |
| Table 4 | `table4_hit1_by_length_twilight.csv` |
| Figure 1 | `figure_scatter_length_vs_similarity.png` |

## Known gaps (scripts are archived as-is)

- `final__train_test_split/split.py` uses `gzip.open` but has no `import gzip`; it fails as archived.
- `models_analysis/diamond.sh` ends with `bash run_pbert.sh …`; `run_pbert.sh` is not archived. It was a
  wrapper that activated the Python environment and ran the given script; call the formatter directly.
- `format_diamond.py` in `non-cog` mode raises `KeyError: 'cog_id'`. The archived UniRef90 CSVs
  (`,qseqid,pident` with an index column) match the output of the root-level `extract.py`, so use that.
- The script that split UniRef90 into 30 chunks is not archived.
- `settings.py` and the shell scripts write to `results_model_analysis/`; the notebook reads
  `models_analysis/results/`. The moves above bridge that; `results_model_analysis/` must exist beforehand.
- Tables and the figure were pasted into the `.docx` by hand; there is no build script for the document.
