"""E4. What a trial of hybrids that share parents can resolve.

Two prediction models are compared with Williams's test for two correlations that share a variable,
read on the number of validation hybrids. Three things the test does not see are varied here: the
hybrids of a factorial share parents, so their prediction errors are not independent; the two models
are trained on the same records, so their predictions are themselves correlated, and the test gains
power from that correlation; and the validation phenotype carries plot error.

Each predictor is built with an exact correlation with the true genetic value, and with a share of
its error carried by the parents rather than by the cross. Reproducible from SEED.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "sim"))
import core  # noqa: E402

SEED = 20270101
N_PARENTS_PER_POOL = 30
N_CROSS = 150
H2_PLOT = 0.30
SCA_SHARE = 0.20
PARENTAL_ERROR_SHARE = 0.50   # share of a model's prediction error that follows the parents
ACC_BASE = 0.40               # correlation of the simpler model with the validation phenotype
MARGINS = (0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30)
R23_GRID = (0.30, 0.60, 0.85)  # correlation between the two models' predictions
PLOTS_GRID = (1, 4)            # plots behind the validation value of one hybrid
TRIALS = 4000
ALPHA = 0.05


def williams(r12: float, r13: float, r23: float, n: int) -> float:
    """Williams's t for the difference between two correlations that share one variable."""
    det = 1.0 - r12 ** 2 - r13 ** 2 - r23 ** 2 + 2.0 * r12 * r13 * r23
    rbar = (r12 + r13) / 2.0
    denom = 2.0 * (n - 1) / (n - 3) * det + rbar ** 2 * (1.0 - r23) ** 3
    if denom <= 0:
        return 0.0
    return (r13 - r12) * math.sqrt((n - 1) * (1.0 + r23) / denom)


def psi_for(r23: float, rg1: float, rg2: float) -> float:
    """Correlation the two prediction errors need for predictions to correlate at r23."""
    num = r23 - rg1 * rg2
    den = math.sqrt(max(1e-9, (1 - rg1 ** 2) * (1 - rg2 ** 2)))
    return float(np.clip(num / den, -0.95, 0.95))


def binom_se(count: int, trials: int) -> float:
    """Standard error of an observed rejection rate."""
    p = count / trials
    return math.sqrt(max(p * (1.0 - p), 0.0) / trials)


def h2_of_mean(h2: float, plots: int) -> float:
    """Heritability of a mean over plots of the same hybrid."""
    return h2 * plots / (h2 * plots + 1.0 - h2)


def draw_arrays(rng: np.random.Generator, rg1: float, rg2: float, r23: float,
                shared_parents: bool, plots: int):
    """One trial, returning the arrays themselves so a block test can be applied to them."""
    gca_var = (1.0 - SCA_SHARE) / 2.0
    psi = psi_for(r23, rg1, rg2)
    if shared_parents:
        a = rng.standard_normal(N_PARENTS_PER_POOL) * math.sqrt(gca_var)
        b = rng.standard_normal(N_PARENTS_PER_POOL) * math.sqrt(gca_var)
        pair = rng.choice(N_PARENTS_PER_POOL ** 2, size=N_CROSS, replace=False)
        fi = pair // N_PARENTS_PER_POOL
        mi = pair % N_PARENTS_PER_POOL
        par = a[fi] + b[mi]
        lam = PARENTAL_ERROR_SHARE
        root = math.sqrt(max(0.0, 1.0 - psi ** 2))
        ea = rng.standard_normal((2, N_PARENTS_PER_POOL))
        eb = rng.standard_normal((2, N_PARENTS_PER_POOL))
        ea[1] = psi * ea[0] + root * ea[1]
        eb[1] = psi * eb[0] + root * eb[1]
        err_par = (ea[:, fi] + eb[:, mi]) / math.sqrt(2.0)
    else:
        par = rng.standard_normal(N_CROSS) * math.sqrt(2.0 * gca_var)
        fi = np.arange(N_CROSS)
        mi = np.arange(N_CROSS)
        lam = 0.0
        err_par = np.zeros((2, N_CROSS))
    g = par + rng.standard_normal(N_CROSS) * math.sqrt(SCA_SHARE)
    y = g + rng.standard_normal(N_CROSS) * math.sqrt((1.0 - H2_PLOT) / (H2_PLOT * plots))
    u1 = rng.standard_normal(N_CROSS)
    u2 = psi * u1 + math.sqrt(max(0.0, 1 - psi ** 2)) * rng.standard_normal(N_CROSS)
    eps = np.vstack([math.sqrt(lam) * err_par[0] + math.sqrt(1 - lam) * u1,
                     math.sqrt(lam) * err_par[1] + math.sqrt(1 - lam) * u2])
    p1 = rg1 * g + math.sqrt(max(0.0, 1 - rg1 ** 2)) * eps[0]
    p2 = rg2 * g + math.sqrt(max(0.0, 1 - rg2 ** 2)) * eps[1]
    return p1, p2, y, fi, mi


def fisher_difference(p1: np.ndarray, p2: np.ndarray, y: np.ndarray) -> float:
    """Difference between the two Fisher z of the model correlations with the phenotype."""
    r12 = float(np.corrcoef(p1, y)[0, 1])
    r13 = float(np.corrcoef(p2, y)[0, 1])
    return (math.atanh(max(-0.999, min(0.999, r13)))
            - math.atanh(max(-0.999, min(0.999, r12))))


def jackknife_variance(p1: np.ndarray, p2: np.ndarray, y: np.ndarray,
                       groups: np.ndarray) -> float:
    """Delete-one-group jackknife variance of the difference between the two Fisher z."""
    vals = []
    for q in np.unique(groups):
        keep = groups != q
        if keep.sum() > 5:
            vals.append(fisher_difference(p1[keep], p2[keep], y[keep]))
    v = np.asarray(vals)
    n_b = v.size
    if n_b < 3:
        return float("nan")
    return (n_b - 1) / n_b * float(((v - v.mean()) ** 2).sum())


def overlap_jackknife_variance(p1: np.ndarray, p2: np.ndarray, y: np.ndarray,
                               fi: np.ndarray, mi: np.ndarray) -> float:
    """Delete-one-parent jackknife over one list holding the parents of both pools.

    A cross goes out whenever either of its parents is the one left out, so the deleted sets
    overlap and every cross goes out twice over a pass. The estimator is the usual delete-one-group
    formula over however many parents there are, and it is conservative for that reason; the
    two-way form below is what takes the double count away.
    """
    vals = []
    for idx in (fi, mi):
        for q in np.unique(idx):
            keep = idx != q
            if keep.sum() > 5:
                vals.append(fisher_difference(p1[keep], p2[keep], y[keep]))
    v = np.asarray(vals)
    n_b = v.size
    if n_b < 3:
        return float("nan")
    return (n_b - 1) / n_b * float(((v - v.mean()) ** 2).sum())


# how often the inclusion and exclusion variance came out negative and had to be floored
NEGATIVE_TWO_WAY = [0, 0]


def parent_block_t(p1: np.ndarray, p2: np.ndarray, y: np.ndarray,
                   fi: np.ndarray, mi: np.ndarray, shared_parents: bool,
                   two_way: bool = True) -> float:
    """Jackknife t for the difference between the two accuracies, over parents.

    A hybrid shares its female parent with some hybrids and its male parent with others, so it
    belongs to two groups at once. Deleting one parent at a time, in one list that mixes the two
    pools, counts every hybrid twice. The two-way form adds the variance from deleting a female
    parent to the variance from deleting a male parent and subtracts the variance from deleting a
    single hybrid, which is the inclusion and exclusion rule for two-way clustered data. With
    unrelated hybrids the parent is the hybrid and both forms reduce to the ordinary jackknife.
    """
    d = fisher_difference(p1, p2, y)
    if not shared_parents:
        var = jackknife_variance(p1, p2, y, np.arange(y.size))
    elif two_way:
        v_f = jackknife_variance(p1, p2, y, fi)
        v_m = jackknife_variance(p1, p2, y, mi)
        v_h = jackknife_variance(p1, p2, y, np.arange(y.size))
        NEGATIVE_TWO_WAY[1] += 1
        if v_f + v_m - v_h <= 0:
            NEGATIVE_TWO_WAY[0] += 1
        var = max(v_f + v_m - v_h, 1e-9)
    else:
        var = overlap_jackknife_variance(p1, p2, y, fi, mi)
    if not np.isfinite(var) or var <= 0:
        return 0.0
    return d / math.sqrt(var)


def one_trial(rng: np.random.Generator, rg1: float, rg2: float, r23: float,
              shared_parents: bool, plots: int) -> tuple[float, float, float]:
    """The three correlations of one trial: each model with the trial, and the two with each other."""
    p1, p2, y, _, _ = draw_arrays(rng, rg1, rg2, r23, shared_parents, plots)
    return (float(np.corrcoef(p1, y)[0, 1]), float(np.corrcoef(p2, y)[0, 1]),
            float(np.corrcoef(p1, p2)[0, 1]))


def run(rng: np.random.Generator) -> list[dict]:
    crit = stats.t.ppf(1 - ALPHA / 2, N_CROSS - 3)
    rows = []
    for plots in PLOTS_GRID:
        ceiling = math.sqrt(h2_of_mean(H2_PLOT, plots))
        for r23 in R23_GRID:
            for margin in MARGINS:
                rg1 = ACC_BASE / ceiling
                rg2 = (ACC_BASE + margin) / ceiling
                attainable = rg2 < 0.98
                for shared in (True, False):
                    if not attainable:
                        rows.append({
                            "plots": plots, "ceiling": core.rounded(ceiling), "r23_target": r23,
                            "margin": margin, "shared_parents": shared, "attainable": False,
                            "rejection_rate": None, "effective_hybrids": None,
                        })
                        continue
                    reject = 0
                    z1 = np.empty(TRIALS)
                    obs23 = np.empty(TRIALS)
                    diff = np.empty(TRIALS)
                    for t in range(TRIALS):
                        r12, r13, rr = one_trial(rng, rg1, rg2, r23, shared, plots)
                        if abs(williams(r12, r13, rr, N_CROSS)) > crit:
                            reject += 1
                        z1[t] = math.atanh(max(-0.999, min(0.999, r12)))
                        obs23[t] = rr
                        diff[t] = r13 - r12
                    var_z = float(z1.var(ddof=1))
                    rows.append({
                        "plots": plots,
                        "ceiling": core.rounded(ceiling),
                        "r23_target": r23,
                        "r23_observed": core.rounded(float(obs23.mean())),
                        "margin": margin,
                        "shared_parents": shared,
                        "attainable": True,
                        "accuracy_1_observed": core.rounded(float(np.tanh(z1).mean())),
                        "difference_observed": core.rounded(float(diff.mean())),
                        "rejection_rate": core.rounded(reject / TRIALS),
                        "rejection_se": core.rounded(
                            math.sqrt(reject / TRIALS * (1 - reject / TRIALS) / TRIALS), 4),
                        "var_fisher_z": core.rounded(var_z, 5),
                        "var_z_independent_theory": core.rounded(1.0 / (N_CROSS - 3), 5),
                        "effective_hybrids": core.rounded(3.0 + 1.0 / var_z, 1) if var_z > 0 else None,
                    })
    return rows


def margin_for_power(rows: list[dict], target: float = 0.80) -> list[dict]:
    out = []
    for plots in PLOTS_GRID:
        for r23 in R23_GRID:
            for shared in (True, False):
                pts = sorted([(r["margin"], r["rejection_rate"]) for r in rows
                              if r["plots"] == plots and r["r23_target"] == r23
                              and r["shared_parents"] == shared and r["rejection_rate"] is not None])
                if not pts:
                    continue
                hit = None
                for (m0, p0), (m1, p1) in zip(pts, pts[1:]):
                    if p0 < target <= p1:
                        hit = m0 + (target - p0) * (m1 - m0) / (p1 - p0)
                        break
                out.append({"plots": plots, "r23_target": r23, "shared_parents": shared,
                            "margin_for_80pc_power": None if hit is None else core.rounded(hit, 3),
                            "largest_margin_tested": pts[-1][0],
                            "power_at_largest_margin": pts[-1][1],
                            "size_at_margin_0": pts[0][1]})
    return out


def block_test_arm(rng: np.random.Generator, plots: int = 4, r23: float = 0.60,
                   margins: tuple = MARGINS, trials: int = 1500) -> list[dict]:
    """Williams's test against the parent-block jackknife, in the cells that matter."""
    crit_t = stats.t.ppf(1 - ALPHA / 2, N_CROSS - 3)
    crit_z = stats.norm.ppf(1 - ALPHA / 2)
    ceiling = math.sqrt(h2_of_mean(H2_PLOT, plots))
    rows = []
    for margin in margins:
        rg1 = ACC_BASE / ceiling
        rg2 = (ACC_BASE + margin) / ceiling
        if rg2 >= 0.98:
            continue
        for shared in (True, False):
            rej_w = rej_two = rej_one = 0
            for _ in range(trials):
                p1, p2, y, fi, mi = draw_arrays(rng, rg1, rg2, r23, shared, plots)
                r12 = float(np.corrcoef(p1, y)[0, 1])
                r13 = float(np.corrcoef(p2, y)[0, 1])
                rr = float(np.corrcoef(p1, p2)[0, 1])
                if abs(williams(r12, r13, rr, N_CROSS)) > crit_t:
                    rej_w += 1
                if abs(parent_block_t(p1, p2, y, fi, mi, shared, two_way=True)) > crit_z:
                    rej_two += 1
                if abs(parent_block_t(p1, p2, y, fi, mi, shared, two_way=False)) > crit_z:
                    rej_one += 1
            rows.append({
                "plots": plots, "r23_target": r23, "margin": margin, "shared_parents": shared,
                "trials": trials,
                "rejection_williams": core.rounded(rej_w / trials),
                "rejection_two_way_jackknife": core.rounded(rej_two / trials),
                "rejection_one_way_jackknife": core.rounded(rej_one / trials),
                "se_williams": core.rounded(binom_se(rej_w, trials), 4),
                "se_two_way": core.rounded(binom_se(rej_two, trials), 4),
                "se_one_way": core.rounded(binom_se(rej_one, trials), 4),
            })
    return rows


def main() -> None:
    rng = core.rng_for(SEED)
    rows = run(rng)
    block = block_test_arm(core.rng_for(SEED + 7))
    payload = {
        "stage": "04_power",
        "seed": SEED,
        "settings": {
            "parents_per_pool": N_PARENTS_PER_POOL, "crosses": N_CROSS, "h2_plot": H2_PLOT,
            "sca_share": SCA_SHARE, "parental_error_share": PARENTAL_ERROR_SHARE,
            "accuracy_base": ACC_BASE, "trials": TRIALS, "alpha": ALPHA,
            "plots_grid": list(PLOTS_GRID), "margins": list(MARGINS), "r23_grid": list(R23_GRID),
        },
        "rows": rows,
        "margin_for_power": margin_for_power(rows),
        "parent_block_test": block,
        "two_way_variance_floored": {
            "times": NEGATIVE_TWO_WAY[0], "of": NEGATIVE_TWO_WAY[1],
            "share": core.rounded(NEGATIVE_TWO_WAY[0] / max(NEGATIVE_TWO_WAY[1], 1), 4),
        },
    }
    path = core.write("04_power.json", payload)
    print(f"wrote {path.name}: {len(rows)} rows, {len(block)} block-test rows")


if __name__ == "__main__":
    main()
