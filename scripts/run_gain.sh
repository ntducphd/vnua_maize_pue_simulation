#!/bin/sh
# Replicates of Experiment 5, one process after another. Each call skips a replicate that
# already has its file, so the loop can be stopped and restarted.
#
#   sh scripts/run_gain.sh [first_seed] [last_seed]
#   OUT=results_full/gain sh scripts/run_gain.sh      writes somewhere else
set -eu
cd "$(dirname "$0")/.."
OUT="${OUT:-results/gain}"
mkdir -p "$OUT"
for s in $(seq ${1:-7001} ${2:-7020}); do
  Rscript --vanilla scripts/05_gain.R --seed "$s" --out "$OUT" 2>&1 \
    | grep -v "built under R version"
done
