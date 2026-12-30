# E2 and E3. One replicate of the hybrid design.
#
# Founders are built once and three crossing designs are read from them: a tenth, a quarter and two
# fifths of the parents in each pool are kept out of the crosses that are grown. Within each design,
# four training sizes are drawn from the hybrids whose parents were all grown, and three models
# predict a held-out set of those hybrids (T2), the hybrids with one parent not grown (T1) and the
# hybrids with neither parent grown (T0).
#
#   Rscript scripts/02_hybrids.R --seed 5001 --out results/hybrids [--config test]

# The engine sits beside this script, so a stage runs from any working directory.
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])))
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) default else args[i + 1]
}
seed <- as.integer(get_arg("--seed", "5001"))
outdir <- get_arg("--out", file.path(here, "..", "results/hybrids"))
which_config <- get_arg("--config", "default")
founders_from <- get_arg("--founders", "coalescent")

source(file.path(here, "..", "sim", "hybrids.R"))

cfg <- config_default()
if (which_config == "test") {
  cfg$nPool <- 10; cfg$nChr <- 2; cfg$segSites <- 80; cfg$nQtlPerChr <- 20
  cfg$nSnpPerChr <- 40; cfg$nCross <- 40
}
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
csv <- file.path(outdir, sprintf("acc_%d.csv", seed))
if (file.exists(csv) && is.na(match("--force", args))) {
  cat("replicate", seed, "already done\n"); quit(save = "no")
}

t0 <- Sys.time()
fo <- make_founders(seed, cfg)
SP <- fo$SP
# The relatedness of the parents within a pool is the one quantity the coalescent fixes and a real
# pool does not. With --founders elite the parents are doubled haploids of a few ancestors, exactly
# as the validation run against the published programme builds them, so the same design can be read
# at two levels of relatedness. The coalescent path draws no extra random number, so every replicate
# already deposited reproduces unchanged.
nAncestors <- 12L
if (founders_from == "elite") {
  set.seed(seed + 77L)
  base <- fo$parents
  pool_dh <- function(p) {
    anc <- p[seq_len(min(nAncestors, length(p)))]
    f1 <- randCross(anc, nCrosses = cfg$nPool, nProgeny = 1, simParam = SP)
    makeDH(f1, simParam = SP)
  }
  fo$parents <- c(pool_dh(base[seq_len(cfg$nPool)]),
                  pool_dh(base[cfg$nPool + seq_len(cfg$nPool)]))
}
t_founders <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

plan <- cross_plan(cfg, seed + 1)
set.seed(seed + 2)
hyb <- makeCross(fo$parents, as.matrix(plan[, c("female", "male")]), simParam = SP)
# Set the error variance from the genetic variance of these hybrids, so that the heritability of a
# plot record is exactly the target and Eq. (8) can be read with an unambiguous h2.
gv0 <- gv(hyb)
varE <- sapply(1:2, function(j) var(gv0[, j]) * (1 - cfg$h2[j]) / cfg$h2[j])
hyb <- setPheno(hyb, varE = varE, simParam = SP)

M <- pullSnpGeno(hyb, simParam = SP)
A <- vanraden(M)
D <- dominance_kernel(M)
pool_a <- seq_len(cfg$nPool)
pool_b <- cfg$nPool + seq_len(cfg$nPool)
Mpar <- pullSnpGeno(fo$parents, simParam = SP)
me <- c(hybrids = effective_segments(A),
        pool_a = effective_segments(vanraden(Mpar[pool_a, , drop = FALSE])),
        pool_b = effective_segments(vanraden(Mpar[pool_b, , drop = FALSE])))
# Relatedness is read off the matrix of all parents, both pools together, which is the scale the
# validation run against the published programme reports: a pool built from few ancestors sits above
# the average of the whole set, one drawn straight from the coalescent sits near it.
Gpar <- vanraden(Mpar)
rel_of <- function(idx) {
  g <- Gpar[idx, idx, drop = FALSE]
  mean(g[upper.tri(g)])
}
relatedness <- c(pool_a = rel_of(pool_a), pool_b = rel_of(pool_b))
map_morgan <- sum(sapply(SP$genMap, max))

truth <- gv(hyb)
bvh <- bv(hyb, simParam = SP)
pheno_all <- pheno(hyb)
h2_realised <- sapply(1:2, function(j) var(truth[, j]) / var(pheno_all[, j]))
h2_narrow <- sapply(1:2, function(j) var(bvh[, j]) / var(pheno_all[, j]))

rows <- list()
designs <- list()
for (uf in cfg$untestedGrid) {
  set.seed(seed + 3 + round(1000 * uf))
  n_out <- max(1, round(uf * cfg$nPool))
  untested_f <- sample(pool_a, n_out)
  untested_m <- sample(pool_b, n_out)
  cls <- classify(plan, setdiff(pool_a, untested_f), setdiff(pool_b, untested_m))
  t2_idx <- which(cls == "T2")
  if (length(t2_idx) < 20) next
  set.seed(seed + 4 + round(1000 * uf))
  holdout <- sample(t2_idx, max(5, round(cfg$holdoutFrac * length(t2_idx))))
  train_all <- setdiff(t2_idx, holdout)
  test_idx <- list(T2 = holdout, T1 = which(cls == "T1"), T0 = which(cls == "T0"))
  designs[[length(designs) + 1]] <- data.frame(
    seed = seed, untested_frac = uf, parents_out_per_pool = n_out,
    n_train_available = length(train_all), n_T2 = length(holdout),
    n_T1 = length(test_idx$T1), n_T0 = length(test_idx$T0),
    stringsAsFactors = FALSE)
  sizes <- unique(pmax(10, round(length(train_all) * cfg$trainFracs)))
  for (trait in 1:2) {
    y <- pheno_all[, trait]
    tv <- truth[, trait]
    bvt <- bvh[, trait]
    for (n_train in sizes) {
      set.seed(seed + 500 + n_train + trait + round(1000 * uf))
      tr <- if (n_train >= length(train_all)) train_all else sample(train_all, n_train)
      fa <- fit_gblup(y, tr, A)
      fad <- fit_two_kernel(y, tr, A, D)
      fits <- list(GCA = list(pred = fit_gca(y, tr, plan), w = NA_real_, vu = NA_real_, ve = NA_real_),
                   A = list(pred = fa$pred, w = 0, vu = fa$vu, ve = fa$ve),
                   AD = list(pred = fad$pred, w = fad$w, vu = fad$vu, ve = fad$ve))
      for (mname in names(fits)) {
        pr <- fits[[mname]]$pred
        for (cname in names(test_idx)) {
          idx <- test_idx[[cname]]
          psd <- if (length(idx) > 1) stats::sd(pr[idx]) else NA_real_
          rows[[length(rows) + 1]] <- data.frame(
            seed = seed, untested_frac = uf, trait = trait, model = mname, class = cname,
            n_train = length(tr), n_test = length(idx),
            acc = if (!is.na(psd) && psd > 1e-10) accuracy(pr, tv, idx) else NA_real_,
            acc_bv = if (!is.na(psd) && psd > 1e-10) accuracy(pr, bvt, idx) else NA_real_,
            pred_sd = psd, dom_weight = fits[[mname]]$w,
            h2_set = cfg$h2[trait], h2_realised = h2_realised[trait],
            h2_narrow = h2_narrow[trait],
            me_pool_mean = mean(me[c("pool_a", "pool_b")]), me_hybrids = me[["hybrids"]],
            stringsAsFactors = FALSE)
        }
      }
    }
  }
}
acc <- do.call(rbind, rows)
write.csv(acc, csv, row.names = FALSE)
write.csv(do.call(rbind, designs), file.path(outdir, sprintf("design_%d.csv", seed)), row.names = FALSE)
write.csv(data.frame(
  seed = seed, n_parents = 2 * cfg$nPool, n_cross = cfg$nCross,
  distinct_females = length(unique(plan$female)), distinct_males = length(unique(plan$male)),
  me_hybrids = me[["hybrids"]], me_pool_a = me[["pool_a"]], me_pool_b = me[["pool_b"]],
  map_morgan = map_morgan, segSites = cfg$segSites, nQtlPerChr = cfg$nQtlPerChr,
  h2_full = h2_realised[1], h2_low = h2_realised[2],
  h2_narrow_full = h2_narrow[1], h2_narrow_low = h2_narrow[2],
  var_gv_full = var(truth[, 1]), var_gv_low = var(truth[, 2]),
  var_bv_full = var(bvh[, 1]), var_bv_low = var(bvh[, 2]),
  cor_gv_levels = cor(truth[, 1], truth[, 2]),
  founders = founders_from,
  relatedness_pool_a = relatedness[["pool_a"]], relatedness_pool_b = relatedness[["pool_b"]],
  seconds_founders = t_founders,
  seconds_total = as.numeric(difftime(Sys.time(), t0, units = "secs")),
  alphasimr = as.character(packageVersion("AlphaSimR")), r_version = paste0(R.version$major, ".", R.version$minor),
  stringsAsFactors = FALSE
), file.path(outdir, sprintf("genome_%d.csv", seed)), row.names = FALSE)

cat(sprintf("seed %d (%s): %d rows, Me pools %.0f, Me hybrids %.0f, relatedness %.3f, h2 %.2f/%.2f, %.0f s\n",
            seed, founders_from, nrow(acc), mean(me[c("pool_a", "pool_b")]), me[["hybrids"]],
            mean(relatedness), h2_realised[1], h2_realised[2],
            as.numeric(difftime(Sys.time(), t0, units = "secs"))))
