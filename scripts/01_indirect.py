"""E1. An image as an indirect measurement: shared plot error, and what repeated flights recover.

Part A tests Eq. (6) and Eq. (7) of the review: the correlation between an image feature and yield
carries a genetic part and a shared plot error, and the correlated response from selecting on the
image is i_x/i_y * h_x/h_y * |r_g|. Phenotypes are drawn for 150 entries, the top tenth is selected on
the image, and the realised gain in the true breeding value of yield is compared with the formula and
with what a programme would predict if it read the phenotypic correlation as the genetic one.

Part B tests Eq. (4): canopy cover follows a stochastic logistic curve, read on a few dates with
error. Cover on one late date is compared with a rate estimated from several dates, as a trait to
select on.

Reproducible from SEED; writes results/01_indirect.json.
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "sim"))
import core  # noqa: E402

SEED = 20261230
N_ENTRIES = 150          # hybrids in one trial, the size of the planned design
P_SELECT = 0.10          # proportion selected
REPS_A = 4000            # trials simulated in part A
REPS_B = 400             # trials simulated in part B
H2_IMAGE = 0.50          # heritability of the image feature on a plot basis
H2_YIELD = 0.30          # heritability of fresh ear yield under low supply
RG_GRID = (0.0, 0.3, 0.5, 0.7)
RE_GRID = (0.0, 0.3, 0.6)

DAYS = 70                # days from emergence to harvest of fresh ears
FIRST_FLIGHT, LAST_FLIGHT = 21, 63   # the campaign covers the phase of active growth
C0 = 0.02                # cover at emergence
R_MEAN, R_SD = 0.11, 0.015
K_MEAN, K_SD = 0.90, 0.06
RG_RATE_YIELD = 0.6      # genetic correlation between the rate of increase and yield
RG_CEILING_YIELD = 0.3   # genetic correlation between the ceiling and yield
FLIGHTS = (1, 3, 5, 8)
SIGMA_C_GRID = (0.05, 0.15)    # process noise of the growth curve
SIGMA_OBS_GRID = (0.01, 0.03)  # error of one image, on the scale of cover


def part_a(rng: np.random.Generator) -> dict:
    """Realised correlated response against Eq. (7), with and without shared plot error."""
    hx, hy = np.sqrt(H2_IMAGE), np.sqrt(H2_YIELD)
    i_sel = core.intensity(P_SELECT)
    out = []
    for rg in RG_GRID:
        for re in RE_GRID:
            for same_plot in (True, False):
                cr = np.empty(REPS_A)
                direct = np.empty(REPS_A)
                rxy = np.empty(REPS_A)
                for b in range(REPS_A):
                    gx, gy = core.bivariate(N_ENTRIES, rg, rng)
                    ex, ey = core.bivariate(N_ENTRIES, re if same_plot else 0.0, rng)
                    x = hx * gx + np.sqrt(1 - H2_IMAGE) * ex
                    y = hy * gy + np.sqrt(1 - H2_YIELD) * ey
                    cr[b] = core.select_mean(gy, x, P_SELECT)
                    direct[b] = core.select_mean(gy, y, P_SELECT)
                    rxy[b] = float(np.corrcoef(x, y)[0, 1])
                mean_cr, mean_direct, mean_rxy = cr.mean(), direct.mean(), rxy.mean()
                predicted = hx / hy * abs(rg)
                naive = hx / hy * abs(mean_rxy)
                out.append({
                    "r_g": rg,
                    "r_e": re,
                    "same_plot": same_plot,
                    "r_xy_observed": core.rounded(mean_rxy),
                    "r_xy_expected": core.rounded(
                        hx * hy * rg + np.sqrt((1 - H2_IMAGE) * (1 - H2_YIELD)) * (re if same_plot else 0.0)),
                    "response_image": core.rounded(mean_cr),
                    "response_yield": core.rounded(mean_direct),
                    "ratio_realised": core.rounded(mean_cr / mean_direct),
                    "ratio_equation7": core.rounded(predicted),
                    "ratio_from_phenotypic_r": core.rounded(naive),
                    "overstatement": core.rounded(naive - predicted),
                    "se_ratio": core.rounded(cr.std(ddof=1) / abs(mean_direct) / np.sqrt(REPS_A), 5),
                })
    return {"selection_intensity": core.rounded(i_sel), "rows": out}


def grow(n: int, r: np.ndarray, k: np.ndarray, sigma_c: float, rng: np.random.Generator) -> np.ndarray:
    """Euler-Maruyama paths of dC = rC(1 - C/K)dt + sigma_C C dW on a daily grid."""
    c = np.full(n, C0)
    path = np.empty((DAYS + 1, n))
    path[0] = c
    for t in range(1, DAYS + 1):
        dw = rng.standard_normal(n)
        c = c + r * c * (1.0 - c / k) + sigma_c * c * dw
        c = np.clip(c, 1e-4, 1.0)   # cover is a fraction of the ground
        path[t] = c
    return path


def rate_from_flights(z: np.ndarray, days: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Rate and ceiling per entry from the relative growth rate of consecutive images.

    For the logistic curve, d log C / dt = r (1 - C / K), so the relative growth rate between two
    images is linear in cover with intercept r and slope -r/K. Three images give two rates and
    determine both; more images give a least-squares line. Nothing outside the images is used.
    """
    zc = np.clip(z, 1e-3, None)
    dt = np.diff(days)[:, None]
    rgr = np.diff(np.log(zc), axis=0) / dt
    mid = (zc[:-1] + zc[1:]) / 2.0
    xm = mid - mid.mean(axis=0)
    ym = rgr - rgr.mean(axis=0)
    denom = (xm * xm).sum(axis=0)
    slope = np.where(denom > 0, (xm * ym).sum(axis=0) / np.where(denom > 0, denom, 1.0), 0.0)
    rate = rgr.mean(axis=0) - slope * mid.mean(axis=0)
    ceiling = np.where(slope < 0, -rate / np.where(slope < 0, slope, -1.0), np.nan)
    return rate, ceiling


def standardise(v: np.ndarray) -> np.ndarray:
    """Centre and scale a trait within the trial, as an index would."""
    sd = float(v.std(ddof=1))
    return (v - v.mean()) / (sd if sd > 0 else 1.0)


def best_index(X: np.ndarray, truth: np.ndarray) -> float:
    """The most any linear index of these images could be worth: the multiple correlation.

    Index weights estimated inside the trial carry their own error, and with a weak criterion the
    estimated weight changes sign often enough to drag the average down, which says more about
    the estimate than about the images. The multiple correlation of the true value on the images
    is the ceiling of every such index, it is computed the same way for one image and for eight,
    and it is adjusted here for the number of columns fitted.
    """
    n = truth.size
    A = np.column_stack([np.ones(n)] + [standardise(X[:, j]) for j in range(X.shape[1])])
    coef, *_ = np.linalg.lstsq(A, truth, rcond=None)
    resid = truth - A @ coef
    sst = float(((truth - truth.mean()) ** 2).sum())
    if sst <= 0:
        return 0.0
    r2 = 1.0 - float((resid ** 2).sum()) / sst
    p = X.shape[1]
    r2_adj = 1.0 - (1.0 - r2) * (n - 1) / max(n - p - 1, 1)
    return float(np.sqrt(max(r2_adj, 0.0)))


def part_b(rng: np.random.Generator) -> dict:
    """What a campaign of flights is worth against one well-timed image of the same season."""
    rows = []
    for sigma_c in SIGMA_C_GRID:
        for sigma_obs in SIGMA_OBS_GRID:
            acc = {f: np.empty(REPS_B) for f in FLIGHTS}
            acc_k = {f: np.empty(REPS_B) for f in FLIGHTS}
            acc_g = {f: np.empty(REPS_B) for f in FLIGHTS}
            acc_kk = {f: np.empty(REPS_B) for f in FLIGHTS}
            acc_ix = {f: np.empty(REPS_B) for f in FLIGHTS}
            acc_cv = {f: np.empty(REPS_B) for f in FLIGHTS}
            resp = {f: np.empty(REPS_B) for f in FLIGHTS}
            resp_ix = {f: np.empty(REPS_B) for f in FLIGHTS}
            for b in range(REPS_B):
                a_r = rng.standard_normal(N_ENTRIES)
                a_k = rng.standard_normal(N_ENTRIES)
                rest = np.sqrt(max(0.0, 1.0 - RG_RATE_YIELD ** 2 - RG_CEILING_YIELD ** 2))
                gy = RG_RATE_YIELD * a_r + RG_CEILING_YIELD * a_k + rest * rng.standard_normal(N_ENTRIES)
                r = R_MEAN + R_SD * a_r
                k = K_MEAN + K_SD * a_k
                path = grow(N_ENTRIES, r, k, sigma_c, rng)
                for f in FLIGHTS:
                    days = (np.array([LAST_FLIGHT]) if f == 1
                            else np.linspace(FIRST_FLIGHT, LAST_FLIGHT, f).round().astype(int))
                    z = path[days] + sigma_obs * rng.standard_normal((f, N_ENTRIES))
                    late = z[-1]            # the image of the last date the campaign flew
                    if f == 1:
                        trait = late
                        khat = late
                        cols = [late]
                    else:
                        trait, khat = rate_from_flights(z, days.astype(float))
                        khat = np.where(np.isfinite(khat), khat, np.nanmedian(khat))
                        khat = np.clip(khat, 0.1, 3.0)
                        cols = [trait, khat]
                    # the growth parameters alone, and the same parameters with the late image
                    index = np.column_stack(cols)
                    both = np.column_stack(cols + ([] if f == 1 else [late]))
                    acc[f][b] = float(np.corrcoef(trait, r)[0, 1])
                    acc_k[f][b] = float(np.corrcoef(trait, k)[0, 1])
                    acc_kk[f][b] = float(np.corrcoef(khat, k)[0, 1])
                    acc_g[f][b] = float(np.corrcoef(late, gy)[0, 1])
                    acc_ix[f][b] = best_index(index, gy)
                    acc_cv[f][b] = best_index(both, gy)
                    resp[f][b] = core.select_mean(gy, late, P_SELECT)
                    resp_ix[f][b] = core.select_mean(gy, index[:, 0], P_SELECT)
            for f in FLIGHTS:
                rows.append({
                    "sigma_C": sigma_c,
                    "sigma_obs": sigma_obs,
                    "flights": f,
                    "first_day": int(LAST_FLIGHT if f == 1 else FIRST_FLIGHT),
                    "acc_rate": core.rounded(acc[f].mean()),
                    "acc_rate_sd": core.rounded(acc[f].std(ddof=1)),
                    "acc_ceiling": core.rounded(acc_k[f].mean()),
                    "acc_breeding_value": core.rounded(acc_g[f].mean()),
                    "acc_breeding_value_sd": core.rounded(acc_g[f].std(ddof=1)),
                    "acc_ceiling_estimate": core.rounded(acc_kk[f].mean()),
                    "acc_index": core.rounded(acc_ix[f].mean()),
                    "acc_index_sd": core.rounded(acc_ix[f].std(ddof=1)),
                    "acc_index_with_late_image": core.rounded(acc_cv[f].mean()),
                    "acc_index_with_late_image_sd": core.rounded(acc_cv[f].std(ddof=1)),
                    # paired within a replicate: the campaign against the late image it holds
                    "gain_over_late_image": core.rounded(float((acc_cv[f] - acc_g[f]).mean())),
                    "gain_over_late_image_se": core.rounded(
                        float((acc_cv[f] - acc_g[f]).std(ddof=1) / np.sqrt(REPS_B)), 4),
                    "gain_parameters_only": core.rounded(float((acc_ix[f] - acc_g[f]).mean())),
                    "gain_parameters_only_se": core.rounded(
                        float((acc_ix[f] - acc_g[f]).std(ddof=1) / np.sqrt(REPS_B)), 4),
                    "response_yield": core.rounded(resp[f].mean()),
                    "response_index": core.rounded(resp_ix[f].mean()),
                    "response_se": core.rounded(resp[f].std(ddof=1) / np.sqrt(REPS_B), 5),
                    "response_index_se": core.rounded(resp_ix[f].std(ddof=1) / np.sqrt(REPS_B), 5),
                })
    return {"rows": rows}


def main() -> None:
    t0 = time.time()
    rng = core.rng_for(SEED)
    a = part_a(rng)
    b = part_b(core.rng_for(SEED + 1))
    payload = {
        "stage": "01_indirect",
        "seed": SEED,
        "settings": {
            "entries": N_ENTRIES, "selected": P_SELECT, "reps_part_a": REPS_A, "reps_part_b": REPS_B,
            "h2_image": H2_IMAGE, "h2_yield": H2_YIELD, "days": DAYS, "c0": C0,
            "r_mean": R_MEAN, "r_sd": R_SD, "k_mean": K_MEAN, "k_sd": K_SD,
            "rg_rate_yield": RG_RATE_YIELD, "rg_ceiling_yield": RG_CEILING_YIELD,
            "first_flight": FIRST_FLIGHT, "last_flight": LAST_FLIGHT,
        },
        "part_a_shared_error": a,
        "part_b_flights": b,
    }
    path = core.write("01_indirect.json", payload)
    print(f"wrote {path.name}: {len(a['rows'])} rows part A, {len(b['rows'])} rows part B, "
          f"{time.time() - t0:.1f} s")


if __name__ == "__main__":
    main()
