# Shared parents and the number of plots: simulation code and results

Code, seeds and result files behind the article *Shared parents and the number of plots set what a
150-cross maize trial resolves about genomic and image-based selection*.

No field data were collected. Every number the article prints comes from the code here, under the
seed recorded with it, and is written to `results/numbers.json`. The only measured values are the
two tables transcribed from Technow et al. (2014), which score the validation run, and the values
quoted from five published studies in the Discussion. Both sit in `data/`.

## Running

Everything runs on one core.

| Command | What it does | Time |
|---|---|---|
| `sh run_all.sh` | pools the deposited replicates, redraws the figures, rebuilds `results/numbers.json`, checks every file against `checksums/outputs.sha256` | 1 min |
| `sh run_all.sh --full` | runs every experiment again from its seed and compares it with the deposit | 1.7 h |

Stage by stage:

```sh
python scripts/01_indirect.py               # Experiment 1
sh     scripts/run_hybrids.sh 5001 5030     # Experiments 2 and 3, 19 s a replicate
FOUNDERS=elite OUT=results/hybrids_elite \
  sh   scripts/run_hybrids.sh 5001 5030     # the same on a pool of related lines
python scripts/03_accuracy.py               # pools them
python scripts/15_relatedness.py            # the two founder sources against each other
python scripts/04_power.py                  # Experiment 4, 9 min
sh     scripts/run_gain.sh 7001 7020        # Experiment 5, 98 s a replicate
python scripts/06_gain_summary.py           # pools them
sh     scripts/run_technow.sh 9001 9012     # the validation run, 152 s a replicate
python scripts/13_technow_summary.py        # pools it against the published table
python scripts/10_numbers.py                # the numbers the manuscript prints
python scripts/14_figure1.py                # Figure 1; 07, 08, 09 and 11 draw Figures 2 to 5
```

A replicate whose file already exists is skipped, so a loop can be stopped and resumed. `OUT` sends
a loop's replicates somewhere else.

## Requirements

R 4.5.1 with AlphaSimR 3.0.2 and rrBLUP 4.6.3, and Python 3.13 with NumPy, SciPy and Matplotlib:

```sh
Rscript -e 'install.packages(c("AlphaSimR", "rrBLUP"), repos = "https://cloud.r-project.org")'
pip install -r requirements.txt
```

The versions of the deposited run are in `environment/`. The R stages run under `--vanilla` on one
core, so no user profile and no parallel back end takes part in a result.

## Layout

`sim/` holds the two-pool engine and the shared helpers, `scripts/` the fifteen numbered stages in
the order above, `data/` the transcribed tables, `results/` what the stages write per replicate and
pooled, `figures/` the five figures as PDF and PNG at 600 dpi, `checksums/` the ledger.
`DATA_DICTIONARY.md` describes every column of every file.

## Reproducibility

Each stage is a function of its seed: Experiment 1 and the relatedness comparison under 20261230,
Experiment 4 under 20270101, the R loops under 5001 to 5030, 7001 to 7020 and 9001 to 9012, one
seed a replicate. Pooling and figure drawing read the result files and add no randomness, so the
fast path rebuilds `results/numbers.json` and the figures exactly as deposited and
`scripts/checksums.py` proves it. `--full` writes the R replicates into `results_full/`, leaves the
deposit untouched, and reports the largest difference between the two trees.

A rerun changes only the columns that hold wall-clock seconds, which belong to the machine and not
to the result; `scripts/compare_rerun.py` leaves them out. Text files are hashed after their line
endings are normalised, so a checkout on Windows and one on Linux agree. The PDF figures carry the
date they were written and are not hashed; the PNG files are, and depend on Arial being installed.

## Licence and citation

Code under the MIT licence (`LICENSE`); the data tables, the result files and the figures under
CC BY 4.0. The two tables in `data/` are transcriptions of values published by Technow et al.
(2014) and belong to that article. See `CITATION.cff`, and please cite the article rather than the
repository alone.
