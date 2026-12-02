#!/usr/bin/env bash
# Run the full reproduction. Usage:  bash run_all.sh [first_step] [last_step]
# Requires the conda env described in environment.yml (default: ~/envs/seurat_repro)
# and PDAC_DATA_DIR pointing at the Cell Ranger outputs (see scripts/config.R).
set -euo pipefail
cd "$(dirname "$0")"
ENV="${SEURAT_ENV:-$HOME/envs/seurat_repro}"
export PATH="$ENV/bin:$PATH"
export OMP_NUM_THREADS=1
first="${1:-1}"; last="${2:-7}"
mkdir -p results/logs
for f in scripts/0[1-7]_*.R; do
  n=$(basename "$f" | cut -c1-2); n=$((10#$n))
  if (( n < first || n > last )); then continue; fi
  echo ">>> $(date '+%F %T') running $f"
  /usr/bin/time -v Rscript "$f" > "results/logs/$(basename "$f" .R).log" 2>&1 \
    || { echo "FAILED: $f (see results/logs/$(basename "$f" .R).log)"; exit 1; }
done
echo ">>> $(date '+%F %T') all done"
