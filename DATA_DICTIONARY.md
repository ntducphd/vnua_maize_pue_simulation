# Data dictionary

Every file this repository holds is either an input table transcribed from a published paper, a
per-replicate file written by one simulation run, a pooled summary, or a figure. Nothing here is a
measurement from a field trial: all five experiments are simulated, and the two tables under
`data/` that carry published values are transcriptions, with the page they were read from recorded
in the file.

## Codes used in several files

| Code | Meaning |
|---|---|
| `T2` | a cross both of whose parents were grown in the trial |
| `T1` | a cross one of whose parents was grown |
| `T0` | a cross neither of whose parents was grown |
| `GCA` | the parental model: a general combining ability effect for each parent, fitted on the crosses that were grown |
| `A` | the additive marker model, one genomic relationship kernel |
| `AD` | the additive and dominance marker model, two kernels, the dominance weight estimated |
| `trait` 1, 2 | 1 is yield under full nutrition, 2 is yield under low phosphorus supply |
| `acc` | the correlation between a prediction and the genetic value of the cross |
| `acc_bv` | the correlation between a prediction and the breeding value of the cross |
| `seed` | the replicate's seed; it is the only source of randomness in a run |

## `data/` inputs

### `published_technow2014_accuracy.csv`
The prediction accuracies Technow et al. (2014) report, which the validation run is scored against.
`class` is `T2`, `T1` or `T0`, `n_train` the number of training crosses, `accuracy` the published
value and `sd` the published standard deviation.

### `published_technow2014_design.csv`
The design of that study as its Materials and methods state it: `parameter` names the quantity,
`value` is the published figure and `where` the part of the paper it was read from.

### `published_comparisons.csv`
Values quoted in the Discussion from five published studies. `source` is the study
(`zystro2021`, `schrag2009`, `washburn2024`, `santana2026`, `peixoto2025`), `item` the quantity,
`value` the figure, `fmt` how the manuscript prints it, and `note` what the figure is, in the
study's own terms.

## `results/` per-replicate files

### `hybrids/acc_<seed>.csv` (Experiments 2 and 3, 30 seeds)
One row for each combination of holdout design, trait, training size, model and class.
`untested_frac` is the share of each pool's parents kept out of the grown crosses (0.1, 0.25, 0.4);
`n_train` the number of training crosses drawn; `n_test` the size of the class;
`pred_sd` the standard deviation of the predictions in that class, which is zero when the parental
model gives one value to a whole class, in which case `acc` is empty and the class has no ranking;
`dom_weight` the dominance weight the two-kernel model estimated; `h2_set` the plot heritability the
run was given, `h2_realised` the one the founders produced and `h2_narrow` its additive part;
`me_pool_mean` and `me_hybrids` the effective number of independent chromosome segments, counted in
the parental pools and in the crosses themselves.

### `hybrids/design_<seed>.csv`
One row per holdout design: how many parents of each pool were left out
(`parents_out_per_pool`), how many crosses were available for training
(`n_train_available`), and the size of each class.

### `hybrids/genome_<seed>.csv`
The genome and the parameters the replicate realised, one row: the number of parents and crosses,
the distinct females and males, the three segment counts, the map length in Morgans, the number of
segregating sites and of QTL per chromosome, the realised plot heritabilities and their narrow-sense
parts, the genetic variances, the correlation between the two trait levels, the founder source
(`coalescent` or `elite`), the mean relatedness within each pool, the seconds the founders
and the whole replicate took, and the versions of AlphaSimR and R.

### `hybrids_elite/` (Experiments 2 and 3 on a pool of related lines, 30 seeds)
The same three files under the same seeds, with the lines of each pool descended as doubled
haploids from twelve ancestors instead of taken from the coalescent simulation. The two folders
are compared in `15_relatedness.json`.

### `15_relatedness.json`
The two founder sources against each other: the mean relatedness within a pool and the number of
independent segments within a pool for each source, the accuracy for the breeding value at low
supply under the additive model by class of tested parent, and the difference between the two
sources taken within a replicate. Supplementary Table S9 is written from this file.

### `gain/gain_<seed>.csv` (Experiment 5, 20 seeds)
One row per cycle: the aggregate level before and after selection, the plot heritability of the
cycle, the prediction accuracy in each pool, the realised selection intensity in each pool, the
standard deviation of the test-cross values, the number of records, the gain the breeder's equation
expects and the gain realised, and the seconds the cycle took.

### `technow/acc_<seed>.csv` (the validation run, 12 seeds)
One row per founder source, training size, model and class. `source` is `coalescent`, the founders every other experiment uses, or `elite`,
the more closely related alternative; `meanDD` the degree of dominance calibrated to the published share of
specific combining ability; `sca_share` the share the replicate produced; `relatedness` the mean
relatedness within a pool; `acc_published_rule` the accuracy computed the way the published study
computed it and `acc_true` the accuracy against the simulated genetic value.

## `results/` pooled files

`03_accuracy.json`, `04_power.json`, `06_gain.json`, `13_technow.json` and `01_indirect.json` each
hold the pooled estimates of one experiment: a mean, a percentile bootstrap interval over
replicates and a Monte Carlo standard error for every cell, together with the settings the run
used and the number of replicates behind it. `03_accuracy_tidy.csv` and `06_gain_tidy.csv` are the
same per-replicate rows in one flat table, for a reader who prefers a data frame to a JSON tree.

`numbers.json` is the file the manuscript reads. Each key holds `text`, the string the manuscript
prints, and `value`, the number behind it. A key the file does not hold stops the build of the
manuscript, so no printed number can be typed by hand. The prefixes are `e1_` to `e6_` for the
experiments in order, `pub_` for a value quoted from a published study, and `g_` for a general
setting.

`*_run.log` records what each loop printed while it ran, including the seconds a replicate took.

## `figures/`

Five figures, each as PDF and as PNG at 600 dpi. `Figure1_design` is the design of the five
experiments, which is drawn from `numbers.json` alone; `Figure2_indirect` is the image as an
indirect measurement of yield, `Figure3_hybrids` is predicting a hybrid through its parents,
`Figure4_power` is what a trial of hybrids that share parents can resolve, and `Figure5_gain` is
ten cycles of selection against the gain the breeder's equation predicts.
The figures are drawn from the pooled files only, so redrawing them cannot change a number.
