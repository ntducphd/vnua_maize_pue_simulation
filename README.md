# Shared parents and the number of plots: simulation code and results

Code, seeds and result files for the five simulation experiments and the validation run of the
article *Shared parents and the number of plots set what a 150-cross maize trial resolves about
genomic and image-based selection*.

No field data were collected. Every number in the article is produced by the code here, from the
seed recorded with it, and is written to `results/numbers.json`, from which the manuscript takes
it. The only measured values in the repository are two tables transcribed from Technow et al.
(2014), used to score the validation run, and a table of values quoted from five published studies
in the Discussion.

## Running

Everything runs on one core. `run_all.sh` has two paths.

| Command | What it does | Time |
|---|---|---|
| `sh run_all.sh` | Pools the deposited replicates, redraws the five figures, rebuilds `results/numbers.json`, and checks every file against `checksums/outputs.sha256` | about 1 minute |
| `sh run_all.sh --full` | Runs every experiment again from its seed and compares the new replicates with the deposited ones | about 1.5 hours |

The stages can also be run one at a time, in this order:

```sh
python scripts/01_indirect.py                 # Experiment 1, about 10 s
sh     scripts/run_hybrids.sh 5001 5030       # Experiments 2 and 3, about 17 s a replicate
FOUNDERS=elite OUT=results/hybrids_elite \
  sh   scripts/run_hybrids.sh 5001 5030       # the same on a pool of related lines
python scripts/03_accuracy.py                 # pools them
python scripts/15_relatedness.py              # the two founder sources against each other
python scripts/04_power.py                    # Experiment 4, about 9 min
sh     scripts/run_gain.sh 7001 7020          # Experiment 5, about 88 s a replicate
python scripts/06_gain_summary.py             # pools them
sh     scripts/run_technow.sh 9001 9012       # the validation run, about 152 s a replicate
python scripts/13_technow_summary.py          # pools it against the published table
python scripts/10_numbers.py                  # the numbers the manuscript prints
python scripts/14_figure1.py                  # Figure 1, the design
python scripts/07_figure2.py                  # and 08, 09, 11 for Figures 3, 4 and 5
```

A replicate whose file already exists is skipped, so a loop can be stopped and resumed. Set `OUT`
to send a loop's replicates somewhere else: `OUT=results_full/gain sh scripts/run_gain.sh`.

## Requirements

R 4.5.1 with AlphaSimR 3.0.2 and rrBLUP 4.6.3, and Python 3.13 with NumPy, SciPy and Matplotlib:

```sh
Rscript -e 'install.packages(c("AlphaSimR", "rrBLUP"), repos = "https://cloud.r-project.org")'
pip install -r requirements.txt
```

The versions of the deposited run are in `environment/`. The R stages run under `--vanilla`, on one
core, so no user profile and no parallel back end takes part in a result.

## Contents

| Path | What it holds | Where it is used |
|---|---|---|
| `sim/hybrids.R` | the two-pool engine: founders, crossing plans, the three prediction models | Experiments 2, 3, 5 and the validation run |
| `sim/core.py` | random numbers, selection intensity, the percentile bootstrap | Experiments 1 and 4 |
| `sim/figstyle.py` | the figure rules: size, fonts, hues, panel letters | the four figures |
| `scripts/01_indirect.py` | an image trait measured on the same plots as yield, and a flight campaign | §2.2, §3.1, §3.2, Figure 1 |
| `scripts/02_hybrids.R` | one replicate of the holdout designs and the three models | §2.3, §3.3, Figure 2 |
| `scripts/03_accuracy.py` | pools the replicates into accuracy by class, the model contrasts and the Eq. (4) ratios | §2.3, §3.3 |
| `scripts/15_relatedness.py` | pools the two founder sources of Experiments 2 and 3 and takes the paired difference | §2.3, §3.3, Table S9 |
| `scripts/04_power.py` | the size and power of Williams's test and of the two-way jackknife over parents | §2.4, §3.4, Figure 3 |
| `scripts/05_gain.R` | one replicate of ten cycles of selection | §2.5, §3.5 |
| `scripts/06_gain_summary.py` | pools the cycles against the gain Eq. (6) predicts | §2.5, §3.5, Figure 4 |
| `scripts/12_technow.R` | one replicate of the published design, two founder sources | §2.6, §3.6 |
| `scripts/13_technow_summary.py` | pools it against the published accuracies | §2.6, §3.6 |
| `scripts/10_numbers.py` | writes every number the manuscript prints to `results/numbers.json` | the whole article |
| `scripts/14_figure1.py` | Figure 1, the design of the five experiments | §2, Figure 1 |
| `scripts/07_figure2.py`, `08`, `09`, `11` | Figures 2 to 5 | the four result figures |
| `scripts/checksums.py` | writes or checks `checksums/outputs.sha256` | reproducibility check |
| `scripts/compare_rerun.py` | compares a fresh run of the R loops with the deposited replicates | reproducibility check |
| `data/` | the two tables transcribed from Technow et al. (2014) and the values quoted from five published studies | §2.6, Discussion |
| `results/` | what the stages write, per replicate and pooled; `numbers.json` is what the manuscript reads | all sections |
| `figures/` | the five figures, PDF and PNG at 600 dpi | Figures 1 to 5 |
| `environment/` | the R session and the Python versions of the deposited run | §2.8 |

`DATA_DICTIONARY.md` describes every column of every file.

## Reproducibility

Each stage is a function of its seed. Experiment 1 runs under seed 20261230 and Experiment 4 under
20270101; the R loops run under 5001 to 5030, 7001 to 7020 and 9001 to 9012, one seed a replicate.
Pooling and figure drawing read the result files and add no randomness, so the fast path of
`run_all.sh` rebuilds `results/numbers.json` and the figures exactly as deposited, and
`scripts/checksums.py` proves it.

One replicate of Experiments 2 and 3 was run again from this repository and came out identical to
the deposited `acc_5001.csv` and `design_5001.csv`, cell for cell. The only columns that change on
a rerun are the ones that hold wall-clock seconds, which belong to the machine and not to the
result: `seconds_founders` and `seconds_total` in `results/hybrids/genome_<seed>.csv`, and
`seconds` in the gain and validation files. `scripts/compare_rerun.py` leaves them out.

`sh run_all.sh --full` writes the R replicates into `results_full/` and leaves the deposit
untouched, then `scripts/compare_rerun.py` reports the largest difference between the two trees. The
two Python experiments are rewritten in place, where the checksum step compares them.

Text files are hashed after their line endings are normalised, so a checkout on Windows and one on
Linux give the same digest. The PDF figures carry the date they were written and are not hashed.
The PNG files are hashed and depend on the font installed: a machine without Arial redraws them
with every number unchanged and every byte different.

## Licence

Code under the MIT licence (`LICENSE`). The data tables, the result files and the figures under
CC BY 4.0. The two tables under `data/` are transcriptions of values published by Technow et al.
(2014) and belong to that article.

## Citation

See `CITATION.cff`. Please cite the article rather than the repository alone.
