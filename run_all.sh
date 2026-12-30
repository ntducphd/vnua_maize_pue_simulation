#!/bin/sh
# Rebuild every table, every figure and every printed number of the paper.
#
#   sh run_all.sh           pools the deposited replicates, redraws the figures, rebuilds
#                           numbers.json, and checks the result against checksums/outputs.sha256.
#                           About one minute.
#   sh run_all.sh --full    runs every simulation again from its seed, which takes about
#                           1.7 hours on one core, and compares the new replicates with the
#                           deposited ones. The two Python experiments are written in place;
#                           the three R loops write into results_full/ and nothing is overwritten.
#
# PYTHON and RSCRIPT may be set to name the interpreters.
set -eu
cd "$(dirname "$0")"
PYTHON="${PYTHON:-python}"
RSCRIPT="${RSCRIPT:-Rscript}"
PYTHONUTF8=1
export PYTHON RSCRIPT PYTHONUTF8

say() { printf '\n== %s\n' "$1"; }

if [ "${1:-}" = "--full" ]; then
  say "Experiment 1, the image trait, about 10 s"
  "$PYTHON" scripts/01_indirect.py
  say "Experiment 4, what a 150-cross comparison resolves, about 9 min"
  "$PYTHON" scripts/04_power.py
  say "Experiments 2 and 3, 30 replicates, about 9 min"
  OUT=results_full/hybrids sh scripts/run_hybrids.sh 5001 5030
  say "Experiments 2 and 3 on a pool of related lines, 30 replicates, about 9 min"
  OUT=results_full/hybrids_elite FOUNDERS=elite sh scripts/run_hybrids.sh 5001 5030
  say "Experiment 5, 20 replicates, about 30 min"
  OUT=results_full/gain sh scripts/run_gain.sh 7001 7020
  say "The validation run, 12 replicates, about 30 min"
  OUT=results_full/technow sh scripts/run_technow.sh 9001 9012
  say "The new replicates against the deposited ones"
  "$PYTHON" scripts/compare_rerun.py results_full
fi

say "Pooling Experiments 2 and 3"
"$PYTHON" scripts/03_accuracy.py
say "The two founder sources of Experiments 2 and 3 against each other"
"$PYTHON" scripts/15_relatedness.py
say "Pooling Experiment 5"
"$PYTHON" scripts/06_gain_summary.py
say "Pooling the validation run against the published table"
"$PYTHON" scripts/13_technow_summary.py
say "The numbers the manuscript prints"
"$PYTHON" scripts/10_numbers.py
say "Figures 1 to 5"
"$PYTHON" scripts/14_figure1.py
"$PYTHON" scripts/07_figure2.py
"$PYTHON" scripts/08_figure3.py
"$PYTHON" scripts/09_figure4.py
"$PYTHON" scripts/11_figure5.py
say "Checksums"
"$PYTHON" scripts/checksums.py

printf '\nDone.\n'
