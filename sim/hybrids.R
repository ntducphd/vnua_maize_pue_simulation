# Two heterotic pools, their crosses, and prediction of untested hybrids.
#
# The design follows a planned trial of edible maize: inbred parents in two pools, a sample of
# crosses grown at full supply and under one low-nutrient supply, and prediction of hybrids whose
# parents are, or are not, represented among the crosses that were grown. It tests Eq. (3) of the
# review, the covariance between hybrids through their parents, and Eq. (8), the expected accuracy.

suppressPackageStartupMessages({
  library(AlphaSimR)
  library(rrBLUP)
})

config_default <- function() {
  list(
    nPool = 30,          # inbred lines per pool
    nChr = 10,
    segSites = 600,
    nQtlPerChr = 60,
    nSnpPerChr = 300,
    split = 50,          # generations since the pools parted
    nCross = 150,        # hybrids grown
    meanDD = 0.35, varDD = 0.20,   # dominance degree of the trait
    h2 = c(0.55, 0.30),            # plot heritability at full and at low supply
    corA = 0.70,                   # genetic correlation of the trait between supply levels
    untestedGrid = c(0.10, 0.25, 0.40),  # parents kept out of the crosses that are grown
    holdoutFrac = 0.20,            # tested-parent hybrids held out for the T2 class
    trainFracs = c(0.25, 0.50, 0.75, 1.00),
    nThreads = 1
  )
}

make_founders <- function(seed, cfg) {
  set.seed(seed)
  fp <- runMacs(nInd = 2 * cfg$nPool, nChr = cfg$nChr, segSites = cfg$segSites,
                inbred = TRUE, species = "MAIZE", split = cfg$split, nThreads = cfg$nThreads)
  SP <- SimParam$new(fp)
  SP$nThreads <- cfg$nThreads
  corA <- matrix(c(1, cfg$corA, cfg$corA, 1), 2, 2)
  SP$addTraitAD(nQtlPerChr = cfg$nQtlPerChr, mean = c(0, 0), var = c(1, 1),
                meanDD = cfg$meanDD, varDD = cfg$varDD, corA = corA)
  SP$addSnpChip(nSnpPerChr = cfg$nSnpPerChr)
  pop <- newPop(fp, simParam = SP)
  list(SP = SP, parents = pop)
}

cross_plan <- function(cfg, rng_seed) {
  set.seed(rng_seed)
  a <- seq_len(cfg$nPool)
  b <- cfg$nPool + seq_len(cfg$nPool)
  grid <- expand.grid(female = a, male = b)
  grid[sample(nrow(grid), cfg$nCross), , drop = FALSE]
}

vanraden <- function(M) {
  p <- colMeans(M) / 2
  keep <- p > 0.01 & p < 0.99
  M <- M[, keep, drop = FALSE]
  p <- p[keep]
  Z <- sweep(M, 2, 2 * p)
  G <- tcrossprod(Z) / (2 * sum(p * (1 - p)))
  diag(G) <- diag(G) + 1e-6
  G
}

dominance_kernel <- function(M) {
  p <- colMeans(M) / 2
  keep <- p > 0.01 & p < 0.99
  M <- M[, keep, drop = FALSE]
  p <- p[keep]
  H <- ifelse(M == 1, 1, 0)
  W <- sweep(H, 2, 2 * p * (1 - p))
  D <- tcrossprod(W) / sum((2 * p * (1 - p))^2)
  diag(D) <- diag(D) + 1e-6
  D
}

effective_segments <- function(G) {
  off <- G[upper.tri(G)]
  1 / stats::var(off)
}

fit_gblup <- function(y, train, K) {
  n <- length(y)
  yt <- rep(NA_real_, n)
  yt[train] <- y[train]
  Z <- diag(n)
  fit <- rrBLUP::mixed.solve(y = y[train], Z = Z[train, , drop = FALSE], K = K)
  list(pred = as.numeric(fit$u) + as.numeric(fit$beta), ll = fit$LL,
       vu = fit$Vu, ve = fit$Ve)
}

fit_two_kernel <- function(y, train, A, D, weights = c(0, 0.1, 0.2, 0.4, 0.8, 1.6)) {
  best <- NULL
  for (w in weights) {
    f <- fit_gblup(y, train, A + w * D)
    if (is.null(best) || f$ll > best$ll) {
      best <- f
      best$w <- w
    }
  }
  best
}

fit_gca <- function(y, train, plan) {
  mu <- mean(y[train])
  fem <- tapply(y[train] - mu, factor(plan$female[train], levels = unique(plan$female)), mean)
  mal <- tapply(y[train] - mu, factor(plan$male[train], levels = unique(plan$male)), mean)
  gf <- ifelse(is.na(fem[as.character(plan$female)]), 0, fem[as.character(plan$female)])
  gm <- ifelse(is.na(mal[as.character(plan$male)]), 0, mal[as.character(plan$male)])
  as.numeric(mu + gf + gm)
}

classify <- function(plan, tested_f, tested_m) {
  f <- plan$female %in% tested_f
  m <- plan$male %in% tested_m
  ifelse(f & m, "T2", ifelse(f | m, "T1", "T0"))
}

accuracy <- function(pred, truth, idx) {
  if (length(idx) < 5) return(NA_real_)
  as.numeric(stats::cor(pred[idx], truth[idx]))
}
