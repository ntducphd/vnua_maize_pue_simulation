#!/bin/sh
# Replicates of Experiments 2 and 3, one process after another. Each call skips a replicate that
# already has its file, so the loop can be stopped and restarted.
#
#   sh scripts/run_hybrids.sh [first_seed] [last_seed]
#   OUT=results_full/hybrids sh scripts/run_hybrids.sh      writes somewhere else
#   FOUNDERS=elite sh scripts/run_hybrids.sh                a pool of related lines
set -eu
cd "$(dirname "$0")/.."
OUT="${OUT:-results/hybrids}"
FOUNDERS="${FOUNDERS:-coalescent}"
mkdir -p "$OUT"
for s in $(seq ${1:-5001} ${2:-5030}); do
  Rscript --vanilla scripts/02_hybrids.R --seed "$s" --out "$OUT" --founders "$FOUNDERS" 2>&1 \
    | grep -v "built under R version"
done
