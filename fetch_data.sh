#!/usr/bin/env bash
# Download the inputs for README §1 into the repo root.
#
#   ./fetch_data.sh              COG 2024 files only (~2.3 GB)
#   ./fetch_data.sh --diamond    + DIAMOND v2.1.21 linux64 binary as ./diamond
#   ./fetch_data.sh --uniref90   + UniRef90 release 2019_11, split into 30 chunks (~tens of GB, needs seqkit + GNU tar)
#
# Re-running skips files that already exist. Written for Linux (the pipeline itself needs CUDA).
set -euo pipefail
cd "$(dirname "$0")"

COG_URL=https://ftp.ncbi.nlm.nih.gov/pub/COG/COG2024/data
UNIREF_URL=https://ftp.uniprot.org/pub/databases/uniprot/previous_releases/release-2019_11/uniref/uniref2019_11.tar.gz
DIAMOND_URL=https://github.com/bbuchfink/diamond/releases/download/v2.1.21/diamond-linux64.tar.gz
COG_FILES=(COGorg24.faa.gz cog-24.cog.csv cog-24.def.tab cog-24.fun.tab)
N_CHUNKS=30

fetch() {  # fetch <url> <dest>
    [ -s "$2" ] && { echo "exists   $2"; return; }
    echo "download $2"
    curl -fL --retry 5 -C - -o "$2" "$1"
}

# ---------------------------------------------------------------- COG 2024
fetch "$COG_URL/checksum.txt" checksum.txt
for f in "${COG_FILES[@]}"; do fetch "$COG_URL/$f" "$f"; done

echo "verify   md5"
if command -v md5sum >/dev/null; then MD5='md5sum'; else MD5='md5 -r'; fi
for f in "${COG_FILES[@]}"; do
    want=$(grep " $f\$" checksum.txt | cut -d' ' -f1)
    have=$($MD5 "$f" | cut -d' ' -f1)
    [ "$want" = "$have" ] || { echo "md5 mismatch: $f" >&2; exit 1; }
done

# where the scripts expect copies (split.py: cwd; reproduce_all.ipynb: ../03_hits/)
ln -sf ../cog-24.cog.csv 01_split/cog-24.cog.csv
ln -sf ../cog-24.cog.csv 03_hits/cog-24.cog.csv

# ---------------------------------------------------------------- optional
for arg in "$@"; do
    case $arg in
    --diamond)
        if [ -x diamond ]; then echo "exists   diamond"; else
            fetch "$DIAMOND_URL" diamond-linux64.tar.gz
            tar xzf diamond-linux64.tar.gz diamond && rm diamond-linux64.tar.gz
        fi
        ./diamond version
        ;;
    --uniref90)
        command -v seqkit >/dev/null || { echo "seqkit is required to split UniRef90 (https://bioinf.shenwei.me/seqkit/)" >&2; exit 1; }
        fetch "$UNIREF_URL" uniref2019_11.tar.gz
        if [ ! -s uniref90.fasta.gz ]; then
            echo "extract  uniref90.fasta.gz"
            tar xzf uniref2019_11.tar.gz --wildcards --no-anchored 'uniref90.fasta.gz' --transform='s#.*/##'
        fi
        if [ ! -s "splits_uniref90/uniref90.part_$(printf %03d $N_CHUNKS).fasta.gz" ]; then
            echo "split    uniref90.fasta.gz -> splits_uniref90/ ($N_CHUNKS parts)"
            seqkit split2 -p "$N_CHUNKS" -O splits_uniref90 uniref90.fasta.gz
        fi
        ;;
    *) echo "unknown option: $arg" >&2; exit 1 ;;
    esac
done

echo "done"
