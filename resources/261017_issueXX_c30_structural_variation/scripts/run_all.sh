#!/usr/bin/env bash
# Full run over every catalytic component, using the references picked in references.tsv.
# Meant for the cluster: about 22k structure downloads (~3.5 GB), FoldMason on up to ~5,000
# structures per component, and an exhaustive Foldseek all-vs-all per component.
#
#   PY=python BIN=$(dirname $(which foldmason)) bash scripts/run_all.sh [min_centroids]
#
# Components below min_centroids (default 10) are skipped: too few rows to say anything per column.
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
PY=${PY:-python}
MIN=${1:-10}
cd "$ROOT"

[[ -f references.tsv ]] || $PY scripts/00_pick_references.py
tail -n +2 references.tsv | while IFS=$'\t' read -r K N _call _frac REF _rest; do
  if (( N < MIN )) || [[ -z "$REF" ]]; then echo "skip c$K ($N centroids)"; continue; fi
  if [[ -f plots/c${K}_msta_heatmap.png ]]; then echo "done c$K"; continue; fi
  echo "== c$K  $N centroids  reference $REF"
  $PY scripts/01_prepare.py --component "$K" --ref "$REF"
  bash scripts/02_msta.sh "$K"
  $PY scripts/03_analyze.py --component "$K"
  $PY scripts/04_plots.py --component "$K"
done
