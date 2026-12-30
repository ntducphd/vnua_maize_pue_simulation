#!/bin/sh
# Replicates of the validation run against a published programme, one process after another. Each call skips a replicate that
# already has its file, so the loop can be stopped and restarted.
#
#   sh scripts/run_technow.sh [first_seed] [last_seed]
#   OUT=results_full/technow sh scripts/run_technow.sh      writes somewhere else
set -eu
cd "$(dirname "$0")/.."
OUT="${OUT:-results/technow}"
mkdir -p "$OUT"
for s in $(seq ${1:-9001} ${2:-9012}); do
  Rscript --vanilla scripts/12_technow.R --seed "$s" --out "$OUT" 2>&1 \
    | grep -v "built under R version"
done
