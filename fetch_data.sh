#!/bin/bash
# Download the inputs for README §1 into the repo root (the working directory of every script).
#
#   ./fetch_data.sh              COG 2024 files (~2.3 GB), md5-verified
#   ./fetch_data.sh --tools      + ./diamond and ./seqkit linux binaries (the scripts call them by these paths)
#   ./fetch_data.sh --uniref90   + UniRef90 release 2019_11 -> uniref90.fasta.gz (~tens of GB)
#                                  afterwards run: bash 04_uniref90/split.sh
#
# Re-running skips files that already exist.
set -euo pipefail
cd "$(dirname "$0")"

DIAMOND_VERSION=2.1.21
SEQKIT_VERSION=2.9.0
COG_URL=https://ftp.ncbi.nlm.nih.gov/pub/COG/COG2024/data
UNIREF_URL=https://ftp.uniprot.org/pub/databases/uniprot/previous_releases/release-2019_11/uniref/uniref2019_11.tar.gz
DIAMOND_URL=https://github.com/bbuchfink/diamond/releases/download/v$DIAMOND_VERSION/diamond-linux64.tar.gz
SEQKIT_URL=https://github.com/shenwei356/seqkit/releases/download/v$SEQKIT_VERSION/seqkit_linux_amd64.tar.gz
COG_FILES=(COGorg24.faa.gz cog-24.cog.csv cog-24.def.tab cog-24.fun.tab)

fetch() {  # fetch <url> <dest>
    if [ -s "$2" ]; then echo "exists   $2"; return; fi
    echo "download $2"
    wget -q --show-progress -c -O "$2" "$1"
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

# where the scripts expect copies: split.py reads cog-24.cog.csv from its cwd (01_split/),
# reproduce_all.ipynb reads ../03_hits/cog-24.cog.csv
ln -sf ../cog-24.cog.csv 01_split/cog-24.cog.csv
ln -sf ../cog-24.cog.csv 03_hits/cog-24.cog.csv

# ---------------------------------------------------------------- optional
for arg in "$@"; do
    case $arg in
    --tools)
        if [ -x diamond ]; then echo "exists   diamond"; else
            fetch "$DIAMOND_URL" diamond-linux64.tar.gz
            tar xzf diamond-linux64.tar.gz diamond && rm diamond-linux64.tar.gz
        fi
        ./diamond version
        if [ -x seqkit ]; then echo "exists   seqkit"; else
            fetch "$SEQKIT_URL" seqkit_linux_amd64.tar.gz
            tar xzf seqkit_linux_amd64.tar.gz seqkit && rm seqkit_linux_amd64.tar.gz
        fi
        ./seqkit version
        ;;
    --uniref90)
        fetch "$UNIREF_URL" uniref2019_11.tar.gz
        if [ -s uniref90.fasta.gz ]; then echo "exists   uniref90.fasta.gz"; else
            echo "extract  uniref90.fasta.gz"
            tar xzf uniref2019_11.tar.gz --wildcards --no-anchored 'uniref90.fasta.gz' --transform='s#.*/##'
        fi
        echo "next:    bash 04_uniref90/split.sh   (needs ./seqkit; writes splits_uniref90/uniref90.part_001..030.fasta.gz)"
        ;;
    *) echo "unknown option: $arg" >&2; exit 1 ;;
    esac
done

echo "done"
