#!/usr/bin/env bash
# Multiple structural alignment (FoldMason) and all-vs-all TM-scores (Foldseek) for one component.
#   bash scripts/02_msta.sh 2
set -euo pipefail
K=$1
ROOT=$(cd "$(dirname "$0")/.." && pwd)
BIN=${BIN:-/opt/homebrew/Caskroom/miniconda/base/envs/plasticome-tree/bin}
D=$ROOT/data/c$K
mkdir -p "$D/msta" "$D/tmp"

# AA + 3Di MSA, guide tree, per-column LDDT as JSON (report-mode 2), and the HTML viewer (report-mode 1)
"$BIN/foldmason" easy-msa "$D"/structs/*.pdb "$D/msta/msta" "$D/tmp" --refine-iters 100 --refine-seed 1 --report-mode 2 -v 1
"$BIN/foldmason" createdb "$D"/structs/*.pdb "$D/tmp/db" -v 1
"$BIN/foldmason" msa2lddtreport "$D/tmp/db" "$D/msta/msta_aa.fa" "$D/msta/msta.html" \
  --guide-tree "$D/msta/msta.nw" -v 1

# all-vs-all, exhaustive, TM-align scoring
"$BIN/foldseek" easy-search "$D/structs" "$D/structs" "$D/msta/allvall.m8" "$D/tmp/fs" \
  --exhaustive-search 1 --alignment-type 1 -e inf -v 1 \
  --format-output query,target,qtmscore,ttmscore,alntmscore,lddt,fident
# reference vs every centroid, pairwise TM-align alignments: the superposition frame for step 3,
# independent of how the MSTA registered each row
REF=$(ls "$D"/structs/REF_*.pdb)
"$BIN/foldseek" easy-search "$REF" "$D/structs" "$D/msta/ref_pairwise.m8" "$D/tmp/fs2" \
  --exhaustive-search 1 --alignment-type 1 -e inf -v 1 \
  --format-output query,target,qstart,tstart,qaln,taln,alntmscore,ttmscore
rm -rf "$D/tmp"
ls -la "$D/msta"
