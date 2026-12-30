# E6. The simulator against a published experiment.
#
# Technow et al. (2014, Genetics 197:1343) grew 1254 single crosses of 123 Dent and 86 Flint maize
# lines and reported, for grain yield, the accuracy of a genomic prediction for hybrids whose two
# parents, one parent or neither parent was represented in the training set, over training sets of
# 150 to 450 hybrids. Their variance components (their Table 1) and their cross-validation scheme
# (their Figure 1 and the text) are reproduced here in the simulator of this study, and the
# accuracies it returns are compared with the ones they printed (their Table 2).
#
# Nothing is fitted to their accuracies. The simulation is set from their variance components
# alone: the share of specific combining ability in the genetic variance fixes the degree of
# dominance, and the entry-mean heritability fixes the error of an adjusted entry mean.
#
# Two sources of parental lines are run, because the lines of a breeding programme are not a random
# sample of a species. In the first, the lines are drawn from the coalescent, as everywhere else in
# this study. In the second they are doubled haploids of crosses among a few ancestors, which is
# how the lines of an elite pool are actually produced and which makes them relatives.
#
#   Rscript scripts/12_technow.R --seed 9001 --out results/technow

# The engine sits beside this script, so a stage runs from any working directory.
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])))
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) default else args[i + 1]
}
seed <- as.integer(get_arg("--seed", "9001"))
outdir <- get_arg("--out", file.path(here, "..", "results/technow"))
which_config <- get_arg("--config", "default")

source(file.path(here, "..", "sim", "hybrids.R"))

# Published design and variance components for grain yield (Technow et al. 2014, Tables 1 and 2)
PUB <- list(
  nDent = 123L, nFlint = 86L, nCross = 1254L,
  nDentTrain = 90L, nFlintTrain = 53L,
  nTrain = seq(150L, 450L, by = 50L),
  varD = 32.79, varF = 28.12, varS = 8.44, varR = 179.00, H2 = 0.87,
  accT2 = c(0.87, 0.89, 0.90, 0.91, 0.92, 0.92, 0.92),
  accT1 = c(0.82, 0.84, 0.85, 0.85, 0.86, 0.86, 0.86),
  accT0 = c(0.75, 0.76, 0.77, 0.78, 0.78, 0.78, 0.78)
)
PUB$scaShare <- PUB$varS / (PUB$varD + PUB$varF + PUB$varS)

cfg <- config_default()
cfg$nChr <- 10; cfg$segSites <- 600; cfg$nQtlPerChr <- 60; cfg$nSnpPerChr <- 300
cfg$ddGrid <- c(0.10, 0.25, 0.40, 0.60, 0.90, 1.20)  # degrees of dominance the calibration tries
cfg$nAncestors <- 12L          # ancestors behind an elite pool
cfg$sources <- c("coalescent", "elite")
if (which_config == "test") {
  PUB$nDent <- 20L; PUB$nFlint <- 15L; PUB$nCross <- 120L
  PUB$nDentTrain <- 14L; PUB$nFlintTrain <- 9L; PUB$nTrain <- c(30L, 50L)
  cfg$nChr <- 2; cfg$segSites <- 80; cfg$nQtlPerChr <- 20; cfg$nSnpPerChr <- 40
  cfg$ddGrid <- c(0.25, 0.60, 1.20); cfg$nAncestors <- 4L
}
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
csv <- file.path(outdir, sprintf("acc_%d.csv", seed))
if (file.exists(csv) && is.na(match("--force", args))) {
  cat("replicate", seed, "already done\n"); quit(save = "no")
}

dent_ids <- function() seq_len(PUB$nDent)
flint_ids <- function() PUB$nDent + seq_len(PUB$nFlint)
half <- function() max(PUB$nDent, PUB$nFlint)   # runMacs splits an even population in two halves

haplotypes <- function(seed, cfg) {
  set.seed(seed)
  runMacs(nInd = 2L * half(), nChr = cfg$nChr, segSites = cfg$segSites,
          inbred = TRUE, species = "MAIZE", split = cfg$split, nThreads = cfg$nThreads)
}

params <- function(fp, cfg, dds, markers) {
  SP <- SimParam$new(fp)
  SP$nThreads <- cfg$nThreads
  for (dd in dds) {
    SP$addTraitAD(nQtlPerChr = cfg$nQtlPerChr, mean = 0, var = 1,
                  meanDD = dd, varDD = cfg$varDD)
  }
  if (markers) SP$addSnpChip(nSnpPerChr = cfg$nSnpPerChr)
  SP
}

# The parental lines, numbered 1 to nDent for one pool and on from there for the other.
build_parents <- function(fp, SP, source, cfg, seed) {
  base <- newPop(fp, simParam = SP)
  a <- base[seq_len(half())]
  b <- base[half() + seq_len(half())]
  if (source == "coalescent") {
    return(c(a[dent_ids()], b[seq_len(PUB$nFlint)]))
  }
  set.seed(seed + 77L)
  pool <- function(p, n) {
    anc <- p[seq_len(cfg$nAncestors)]
    f1 <- randCross(anc, nCrosses = n, nProgeny = 1, simParam = SP)
    makeDH(f1, simParam = SP)
  }
  c(pool(a, PUB$nDent), pool(b, PUB$nFlint))
}

# The two-way split of the genetic values of an incomplete factorial: a general combining ability
# for each parent and the specific part left over. Parents enter as fixed effects, which for an
# unbalanced factorial is the split that needs no variance model of its own.
sca_share <- function(g, plan) {
  d <- data.frame(g = as.numeric(g), f = factor(plan$female), m = factor(plan$male))
  stats::var(stats::residuals(stats::lm(g ~ f + m, data = d))) / stats::var(d$g)
}

cross_grid <- function(seed) {
  set.seed(seed)
  grid <- expand.grid(female = dent_ids(), male = flint_ids())
  grid[sample(nrow(grid), PUB$nCross), , drop = FALSE]
}

relatedness <- function(G, idx) mean(G[idx, idx][upper.tri(G[idx, idx])])

t0 <- Sys.time()
plan <- cross_grid(seed + 1)
cross_mat <- as.matrix(plan[, c("female", "male")])
fp <- haplotypes(seed, cfg)
rows <- list()

for (source in cfg$sources) {
  # calibration of the degree of dominance, on a parameter set without markers, because the
  # segregating sites cannot carry every trait tried and the marker set at the same time
  SPc <- params(fp, cfg, cfg$ddGrid, markers = FALSE)
  pc <- build_parents(fp, SPc, source, cfg, seed)
  G <- gv(makeCross(pc, cross_mat, simParam = SPc))
  cal <- sapply(seq_along(cfg$ddGrid), function(j) sca_share(G[, j], plan))
  pick <- cfg$ddGrid[which.min(abs(cal - PUB$scaShare))]

  SP <- params(fp, cfg, pick, markers = TRUE)
  parents <- build_parents(fp, SP, source, cfg, seed)
  hyb <- makeCross(parents, cross_mat, simParam = SP)
  truth <- as.numeric(gv(hyb))
  sca_got <- sca_share(truth, plan)

  # the observed value of a hybrid is its adjusted entry mean at the published entry-mean H2
  set.seed(seed + 3L)
  obs <- truth + rnorm(length(truth), 0, sqrt(var(truth) * (1 - PUB$H2) / PUB$H2))

  M <- pullSnpGeno(hyb, simParam = SP)
  A <- vanraden(M)
  D <- dominance_kernel(M)
  Gp <- vanraden(pullSnpGeno(parents, simParam = SP))
  rel <- c(relatedness(Gp, dent_ids()), relatedness(Gp, flint_ids()))

  for (nt in PUB$nTrain) {
    set.seed(seed * 1000L + nt)
    ok <- FALSE
    for (attempt in 1:50) {
      dt <- sample(dent_ids(), PUB$nDentTrain)
      ft <- sample(flint_ids(), PUB$nFlintTrain)
      both <- which(plan$female %in% dt & plan$male %in% ft)
      if (length(both) <= nt) next
      first <- c(sapply(dt, function(i) { k <- both[plan$female[both] == i]
                                          if (length(k)) sample(k, 1) else NA_integer_ }),
                 sapply(ft, function(j) { k <- both[plan$male[both] == j]
                                          if (length(k)) sample(k, 1) else NA_integer_ }))
      first <- unique(first[!is.na(first)])
      if (length(first) > nt) next
      train <- c(first, sample(setdiff(both, first), nt - length(first)))
      ok <- TRUE
      break
    }
    if (!ok) next
    cls <- classify(plan, dt, ft)
    cls[train] <- "train"
    fits <- list(additive = fit_gblup(obs, train, A)$pred,
                 dominance = fit_two_kernel(obs, train, A, D)$pred)
    for (model in names(fits)) {
      for (k in c("T2", "T1", "T0")) {
        idx <- which(cls == k)
        if (length(idx) < 5) next
        rows[[length(rows) + 1]] <- data.frame(
          seed = seed, source = source, n_train = nt, model = model, class = k,
          n = length(idx), meanDD = pick, sca_share = sca_got,
          relatedness = mean(rel),
          # the published quantity: predictive ability over the square root of H2
          acc_published_rule = accuracy(fits[[model]], obs, idx) / sqrt(PUB$H2),
          acc_true = accuracy(fits[[model]], truth, idx))
      }
    }
  }
  cat(sprintf("  %s founders: dominance %.2f, SCA share %.3f against %.3f published, mean relatedness %.3f\n",
              source, pick, sca_got, PUB$scaShare, mean(rel)))
}

acc <- do.call(rbind, rows)
acc$seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
write.csv(acc, csv, row.names = FALSE)
cat(sprintf("replicate %d: %d rows in %.0f s\n", seed, nrow(acc), acc$seconds[1]))
