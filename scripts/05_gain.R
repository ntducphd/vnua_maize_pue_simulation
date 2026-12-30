# E5. Reciprocal recurrent genomic selection in two pools, cycle by cycle, against Eq. (9).
#
# Each cycle grows a sample of test crosses at low supply, trains a genomic model on every record so
# far, selects parents within each pool on the prediction, and intermates them. Three quantities are
# recorded per cycle: the realised gain in hybrid performance, the accuracy of the prediction against
# the true testcross value of the candidates, and the additive variance left in each pool. The
# breeder's equation is then read against what the programme delivered.
#
#   Rscript scripts/05_gain.R --seed 7001 --out results/gain [--config test]

# The engine sits beside this script, so a stage runs from any working directory.
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1])))
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i) || i == length(args)) default else args[i + 1]
}
seed <- as.integer(get_arg("--seed", "7001"))
outdir <- get_arg("--out", file.path(here, "..", "results/gain"))
which_config <- get_arg("--config", "default")
source(file.path(here, "..", "sim", "hybrids.R"))

cfg <- config_default()
cfg$nCandidates <- 60     # candidates per pool in each cycle
cfg$nSelect <- 15         # parents selected per pool
cfg$nTestCross <- 150     # test crosses grown per cycle
cfg$nTester <- 10         # testers behind the true testcross value of a candidate; the
                          # prediction does not use them, so their number sets how precisely
                          # the truth itself is measured
cfg$nReference <- 100     # crosses that measure the level of hybrid performance
cfg$nCycles <- 10
if (which_config == "test") {
  cfg$nPool <- 12; cfg$nChr <- 2; cfg$segSites <- 80; cfg$nQtlPerChr <- 20; cfg$nSnpPerChr <- 40
  cfg$nCandidates <- 20; cfg$nSelect <- 5; cfg$nTestCross <- 40; cfg$nCycles <- 3
  cfg$nReference <- 30
}
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
csv <- file.path(outdir, sprintf("gain_%d.csv", seed))
if (file.exists(csv) && is.na(match("--force", args))) {
  cat("replicate", seed, "already done\n"); quit(save = "no")
}

t0 <- Sys.time()
fo <- make_founders(seed, cfg)
SP <- fo$SP
TRAIT <- 2  # the low-supply trait

pool <- list(A = fo$parents[seq_len(cfg$nPool)],
             B = fo$parents[cfg$nPool + seq_len(cfg$nPool)])

expand_pool <- function(p, n, rng_seed) {
  set.seed(rng_seed)
  plan <- cbind(sample(p@nInd, n, replace = TRUE), sample(p@nInd, n, replace = TRUE))
  plan <- plan[plan[, 1] != plan[, 2], , drop = FALSE]
  while (nrow(plan) < n) {
    extra <- cbind(sample(p@nInd, 1), sample(p@nInd, 1))
    if (extra[1] != extra[2]) plan <- rbind(plan, extra)
  }
  makeDH(makeCross(p, plan[seq_len(n), , drop = FALSE], simParam = SP), simParam = SP)
}

cand <- list(A = expand_pool(pool$A, cfg$nCandidates, seed + 11),
             B = expand_pool(pool$B, cfg$nCandidates, seed + 12))

testcross_value <- function(candidates, testers, rng_seed) {
  set.seed(rng_seed)
  n <- candidates@nInd
  t_idx <- sample(testers@nInd, cfg$nTester, replace = cfg$nTester > testers@nInd)
  plan <- cbind(rep(seq_len(n), each = cfg$nTester), rep(t_idx, times = n))
  cr <- makeCross2(candidates, testers, plan, simParam = SP)
  colMeans(matrix(gv(cr)[, TRAIT], nrow = cfg$nTester))
}

reference_level <- function(a, b, rng_seed) {
  set.seed(rng_seed)
  plan <- cbind(sample(a@nInd, cfg$nReference, replace = TRUE),
                sample(b@nInd, cfg$nReference, replace = TRUE))
  mean(gv(makeCross2(a, b, plan, simParam = SP))[, TRAIT])
}

records_geno <- NULL
records_y <- NULL
rows <- list()
varE <- NULL
for (cycle in seq_len(cfg$nCycles)) {
  set.seed(seed + 1000 + cycle)
  grid <- expand.grid(a = seq_len(cand$A@nInd), b = seq_len(cand$B@nInd))
  plan <- as.matrix(grid[sample(nrow(grid), cfg$nTestCross), ])
  hyb <- makeCross2(cand$A, cand$B, plan, simParam = SP)
  gv0 <- gv(hyb)[, TRAIT]
  # The plot error is the field's, not the population's. It is fixed at the first cycle, so that
  # heritability falls as selection takes the genetic variance away, which is what a programme
  # measures. Resetting it every cycle would hold heritability at 0.30 for ten cycles and make the
  # accuracy of the prediction rise for no reason a field would recognise.
  if (is.null(varE)) varE <- var(gv0) * (1 - cfg$h2[TRAIT]) / cfg$h2[TRAIT]
  hyb <- setPheno(hyb, varE = c(varE, varE), simParam = SP)
  h2_cycle <- var(gv0) / (var(gv0) + varE)
  y <- pheno(hyb)[, TRAIT]
  M <- pullSnpGeno(hyb, simParam = SP)
  records_geno <- rbind(records_geno, M)
  records_y <- c(records_y, y)

  # A candidate is predicted from its own marker genotype, crossed in silico with the mean of
  # the other pool, which is what a breeder has before any test cross of that candidate is grown.
  # Its true value is the mean of the crosses it actually makes with a sample of testers. The two
  # must not come from the same progeny: a candidate whose few realised progeny happened to inherit
  # the better half of its genome would otherwise score high on the prediction and on the truth
  # alike, and the accuracy of the prediction would be read too high in every cycle.
  score <- function(side) {
    other <- if (side == "A") "B" else "A"
    n <- cand[[side]]@nInd
    own <- pullSnpGeno(cand[[side]], simParam = SP)
    opp <- colMeans(pullSnpGeno(cand[[other]], simParam = SP))
    geno <- (own + matrix(opp, nrow = n, ncol = length(opp), byrow = TRUE)) / 2

    set.seed(seed + 2000 + 10L * cycle + (side == "B"))
    tst <- sample(cand[[other]]@nInd, cfg$nTester, replace = cfg$nTester > cand[[other]]@nInd)
    pl <- cbind(rep(seq_len(n), each = cfg$nTester), rep(tst, times = n))
    cr <- if (side == "A") makeCross2(cand$A, cand$B[tst], cbind(pl[, 1], rep(seq_len(cfg$nTester), times = n)), simParam = SP)
          else makeCross2(cand$A[tst], cand$B, cbind(rep(seq_len(cfg$nTester), times = n), pl[, 1]), simParam = SP)
    list(geno = geno, truth = colMeans(matrix(gv(cr)[, TRAIT], nrow = cfg$nTester)))
  }
  sa <- score("A")
  sb <- score("B")
  fit <- rrBLUP::mixed.solve(y = records_y, Z = records_geno - 1)
  pred_a <- as.numeric((sa$geno - 1) %*% fit$u)
  pred_b <- as.numeric((sb$geno - 1) %*% fit$u)

  acc_a <- cor(pred_a, sa$truth)
  acc_b <- cor(pred_b, sb$truth)
  keep_a <- order(pred_a, decreasing = TRUE)[seq_len(cfg$nSelect)]
  keep_b <- order(pred_b, decreasing = TRUE)[seq_len(cfg$nSelect)]
  i_a <- (mean(pred_a[keep_a]) - mean(pred_a)) / sd(pred_a)
  i_b <- (mean(pred_b[keep_b]) - mean(pred_b)) / sd(pred_b)
  sd_a <- sd(sa$truth)
  sd_b <- sd(sb$truth)
  level <- reference_level(cand$A, cand$B, seed + 3000 + cycle)

  rows[[length(rows) + 1]] <- data.frame(
    seed = seed, cycle = cycle, level_before = level, h2_cycle = h2_cycle,
    acc_A = acc_a, acc_B = acc_b, i_A = i_a, i_B = i_b,
    sd_testcross_A = sd_a, sd_testcross_B = sd_b,
    n_records = length(records_y),
    expected_gain = i_a * acc_a * sd_a + i_b * acc_b * sd_b,
    stringsAsFactors = FALSE)

  pool$A <- cand$A[keep_a]
  pool$B <- cand$B[keep_b]
  cand <- list(A = expand_pool(pool$A, cfg$nCandidates, seed + 4000 + cycle),
               B = expand_pool(pool$B, cfg$nCandidates, seed + 5000 + cycle))
}
final_level <- reference_level(cand$A, cand$B, seed + 9999)
out <- do.call(rbind, rows)
out$level_after <- c(out$level_before[-1], final_level)
out$realised_gain <- out$level_after - out$level_before
out$seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
write.csv(out, csv, row.names = FALSE)
cat(sprintf("seed %d: %d cycles, level %.3f to %.3f, mean accuracy %.2f, %.0f s\n",
            seed, cfg$nCycles, out$level_before[1], final_level,
            mean(c(out$acc_A, out$acc_B)), as.numeric(difftime(Sys.time(), t0, units = "secs"))))
