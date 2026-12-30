"""Pool the replicates of E2 and E3 and read them against Eq. (3) and Eq. (8).

Reads analysis/results/hybrids/*.csv, writes results/03_accuracy.json and a tidy table for the
figures. Nothing is drawn here.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "sim"))
import core  # noqa: E402

SEED = 20261231
BOOT = 4000
HYB = Path(__file__).resolve().parents[1] / "results" / "hybrids"
CLASSES = ("T2", "T1", "T0")
MODELS = ("GCA", "A", "AD")


def load() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    acc = pd.concat([pd.read_csv(p) for p in sorted(HYB.glob("acc_*.csv"))], ignore_index=True)
    gen = pd.concat([pd.read_csv(p) for p in sorted(HYB.glob("genome_*.csv"))], ignore_index=True)
    des = pd.concat([pd.read_csv(p) for p in sorted(HYB.glob("design_*.csv"))], ignore_index=True)
    return acc, gen, des


def ci(values: np.ndarray, rng: np.random.Generator) -> dict:
    v = np.asarray([x for x in values if np.isfinite(x)], dtype=float)
    if v.size == 0:
        return {"mean": None, "lo": None, "hi": None, "n": 0}
    lo, hi = core.boot_ci(v, BOOT, rng) if v.size > 2 else (float("nan"), float("nan"))
    return {"mean": core.rounded(v.mean()), "lo": core.rounded(lo), "hi": core.rounded(hi),
            "sd": core.rounded(v.std(ddof=1) if v.size > 1 else float("nan")), "n": int(v.size)}


def full_training(acc: pd.DataFrame) -> pd.DataFrame:
    """The largest training size of each replicate and design."""
    key = ["seed", "untested_frac", "trait"]
    top = acc.groupby(key)["n_train"].transform("max")
    return acc[acc["n_train"] == top]


def by_class(acc: pd.DataFrame, rng: np.random.Generator) -> list[dict]:
    rows = []
    full = full_training(acc)
    for uf in sorted(full["untested_frac"].unique()):
        for trait in (1, 2):
            for model in MODELS:
                for cls in CLASSES:
                    sub = full[(full["untested_frac"] == uf) & (full["trait"] == trait)
                               & (full["model"] == model) & (full["class"] == cls)]
                    s = ci(sub["acc"].to_numpy(), rng)
                    s_bv = ci(sub["acc_bv"].to_numpy(), rng)
                    rows.append({
                        "untested_frac": float(uf), "trait": int(trait), "model": model, "class": cls,
                        "n_test_mean": core.rounded(sub["n_test"].mean(), 1) if len(sub) else None,
                        "n_train_mean": core.rounded(sub["n_train"].mean(), 1) if len(sub) else None,
                        "acc_gv": s, "acc_bv": s_bv,
                        "replicates_without_ranking": int((~np.isfinite(sub["acc"])).sum()),
                    })
    return rows


def training_size(acc: pd.DataFrame, rng: np.random.Generator) -> list[dict]:
    """Accuracy against the number of hybrids phenotyped, at one design and one model."""
    sub = acc[(acc["untested_frac"] == 0.25) & (acc["model"] == "A")].copy()
    # The number of training hybrids differs between replicates, so the four planned sizes are
    # recovered by their rank within a replicate rather than by the count itself.
    sub["step"] = sub.groupby(["seed", "trait", "class"])["n_train"].rank(method="dense").astype(int)
    rows = []
    for trait in (1, 2):
        for cls in CLASSES:
            for step in sorted(sub["step"].unique()):
                g = sub[(sub["trait"] == trait) & (sub["class"] == cls) & (sub["step"] == step)]
                rows.append({
                    "trait": int(trait), "class": cls, "step": int(step),
                    "n_train_mean": core.rounded(g["n_train"].mean(), 1),
                    "n_train_min": int(g["n_train"].min()), "n_train_max": int(g["n_train"].max()),
                    "acc_bv": ci(g["acc_bv"].to_numpy(), rng),
                })
    return rows


def contrasts(acc: pd.DataFrame, rng: np.random.Generator) -> list[dict]:
    """Paired differences between models within a replicate, design, trait and class."""
    full = full_training(acc)
    idx = ["seed", "untested_frac", "trait", "class"]
    wide = full.pivot_table(index=idx, columns="model", values="acc")
    rows = []
    for a, b in (("A", "GCA"), ("AD", "A"), ("AD", "GCA")):
        for uf in sorted(full["untested_frac"].unique()):
            for trait in (1, 2):
                for cls in CLASSES:
                    try:
                        sub = wide.xs((uf, trait, cls), level=("untested_frac", "trait", "class"))
                    except KeyError:
                        continue
                    d = (sub[a] - sub[b]).to_numpy()
                    d = d[np.isfinite(d)]
                    rows.append({
                        "contrast": f"{a} - {b}", "untested_frac": float(uf), "trait": int(trait),
                        "class": cls, **ci(d, rng),
                        "pairs_lost_to_constant_prediction": int(len(sub) - len(d)),
                    })
    return rows


def equation8(acc: pd.DataFrame, gen: pd.DataFrame, rng: np.random.Generator) -> dict:
    """Realised accuracy of the additive model in T2 against rho = sqrt(Nh2 / (Nh2 + Me)).

    The equation can be read on two scales and with two counts of independent segments, and the
    four readings are kept apart here. The scale fixes both the truth the accuracy is measured
    against and the heritability that enters the equation: the breeding value with the narrow
    sense value, the performance of the cross with the realised value. The count of segments is
    either the one the two parent pools carry or the one their crosses carry. Holding the scale
    and changing only the count is what isolates the effect of Me.
    """
    me = gen.set_index("seed")
    sub = acc[(acc["model"] == "A") & (acc["class"] == "T2")].copy()
    sub["me_pool"] = sub["seed"].map(me["me_pool_a"].add(me["me_pool_b"]).div(2))
    sub["me_hyb"] = sub["seed"].map(me["me_hybrids"])
    out = {"variants": []}
    for scale, truth_col, h2_col in (("breeding value", "acc_bv", "h2_narrow"),
                                     ("hybrid performance", "acc", "h2_realised")):
        for me_name, me_col in (("pools", "me_pool"), ("hybrids", "me_hyb")):
            rows, obs = [], []
            for (uf, trait, n_train), g in sub.groupby(["untested_frac", "trait", "n_train"]):
                x = (g["n_train"] * g[h2_col] / g[me_col]).to_numpy()
                realised = g[truth_col].to_numpy()
                ok = np.isfinite(realised) & np.isfinite(x)
                if ok.sum() < 3:
                    continue
                seeds = g["seed"].to_numpy()[ok]
                x, realised = x[ok], realised[ok]
                predicted = np.sqrt(x / (1.0 + x))
                # Inverting the equation for Me is unstable where the accuracy is near zero, so
                # the inversion alone is read on the replicates above 0.2 and says how many.
                usable = realised > 0.2
                implied = g["n_train"].to_numpy()[ok] * g[h2_col].to_numpy()[ok] * (
                    1.0 / np.clip(realised, 1e-3, 0.999) ** 2 - 1.0)
                obs.append(pd.DataFrame({"seed": seeds, "realised": realised,
                                         "predicted": predicted}))
                rows.append({
                    "untested_frac": float(uf), "trait": int(trait), "n_train": int(n_train),
                    "x_mean": core.rounded(float(x.mean())),
                    "accuracy_realised": ci(realised, rng),
                    "accuracy_equation8": core.rounded(float(predicted.mean())),
                    "ratio_realised_to_equation8": core.rounded(float((realised / predicted).mean())),
                    "me_implied_median": core.rounded(float(np.median(implied[usable])), 1)
                    if usable.sum() >= 3 else None,
                    "me_implied_replicates": int(usable.sum()),
                    "me_implied_replicates_dropped": int((~usable).sum()),
                    "me_genome": core.rounded(float(g[me_col].to_numpy()[ok].mean()), 1),
                })
            frame = pd.concat(obs, ignore_index=True) if obs else pd.DataFrame()
            out["variants"].append({
                "definition": f"{scale}, {me_name}", "scale": scale, "segments": me_name,
                "rows": rows, "summary": equation8_summary(rows, frame, rng)})
    return out


def equation8_summary(rows: list[dict], obs: pd.DataFrame, rng: np.random.Generator) -> dict:
    """How closely the realised accuracy follows Eq. (8), over every cell and every replicate.

    The resampling unit is the replicate, because the cells of one replicate share its genome and
    its parents. No cell is dropped for the value it returned.
    """
    cell = np.array([(r["accuracy_realised"]["mean"], r["accuracy_equation8"]) for r in rows
                     if r["accuracy_realised"]["mean"] is not None], dtype=float)
    if cell.shape[0] < 3 or obs.empty:
        return {"cells": int(cell.shape[0])}
    cell_ratio = cell[:, 0] / cell[:, 1]
    ratio = (obs["realised"] / obs["predicted"]).to_numpy()
    seeds = obs["seed"].to_numpy()
    uniq = np.unique(seeds)
    draws = np.empty(BOOT)
    for i in range(BOOT):
        pick = rng.choice(uniq, size=uniq.size, replace=True)
        draws[i] = float(np.concatenate([ratio[seeds == s] for s in pick]).mean())
    lo, hi = (float(np.quantile(draws, 0.025)), float(np.quantile(draws, 0.975)))
    slope = float(np.sum(cell[:, 0] * cell[:, 1]) / np.sum(cell[:, 1] ** 2))
    implied = [r["me_implied_median"] for r in rows if r["me_implied_median"] is not None]
    return {
        "cells": int(cell.shape[0]),
        "replicates": int(uniq.size),
        "observations": int(ratio.size),
        "ratio_mean": core.rounded(float(ratio.mean())),
        "ratio_lo": core.rounded(lo), "ratio_hi": core.rounded(hi),
        "ratio_cell_min": core.rounded(float(cell_ratio.min())),
        "ratio_cell_max": core.rounded(float(cell_ratio.max())),
        "cells_below_one": int((cell_ratio < 1.0).sum()),
        "observations_below_one": int((ratio < 1.0).sum()),
        "slope_through_origin": core.rounded(slope),
        "me_implied_median_of_cells": core.rounded(float(np.median(implied)), 1) if implied else None,
        "me_implied_min": core.rounded(float(np.min(implied)), 1) if implied else None,
        "me_implied_max": core.rounded(float(np.max(implied)), 1) if implied else None,
    }


def class_contrasts(acc: pd.DataFrame, rng: np.random.Generator) -> list[dict]:
    """Paired differences between the three classes of cross, within a replicate and a model."""
    full = full_training(acc)
    idx = ["seed", "untested_frac", "trait", "model"]
    wide = full.pivot_table(index=idx, columns="class", values="acc_bv")
    rows = []
    for a, b in (("T2", "T1"), ("T1", "T0"), ("T2", "T0")):
        for uf in sorted(full["untested_frac"].unique()):
            for trait in (1, 2):
                for model in MODELS:
                    try:
                        g = wide.xs((uf, trait, model), level=("untested_frac", "trait", "model"))
                    except KeyError:
                        continue
                    if a not in g.columns or b not in g.columns:
                        continue
                    d = (g[a] - g[b]).to_numpy()
                    d = d[np.isfinite(d)]
                    rows.append({
                        "contrast": f"{a} - {b}", "untested_frac": float(uf), "trait": int(trait),
                        "model": model, **ci(d, rng),
                        "pairs_lost_to_constant_prediction": int(len(g) - len(d)),
                    })
    return rows


def designs(des: pd.DataFrame) -> list[dict]:
    rows = []
    for uf, g in des.groupby("untested_frac"):
        rows.append({
            "untested_frac": float(uf),
            "parents_out_per_pool": core.rounded(g["parents_out_per_pool"].mean(), 1),
            "train_available": core.rounded(g["n_train_available"].mean(), 1),
            "n_T2": core.rounded(g["n_T2"].mean(), 1),
            "n_T1": core.rounded(g["n_T1"].mean(), 1),
            "n_T0": core.rounded(g["n_T0"].mean(), 1),
        })
    return rows


def main() -> None:
    acc, gen, des = load()
    rng = core.rng_for(SEED)
    payload = {
        "stage": "03_accuracy",
        "seed": SEED,
        "replicates": int(gen["seed"].nunique()),
        "genome": {
            "me_pool_mean": core.rounded(float((gen["me_pool_a"] + gen["me_pool_b"]).mean() / 2), 1),
            "me_hybrids": core.rounded(float(gen["me_hybrids"].mean()), 1),
            "map_morgan": core.rounded(float(gen["map_morgan"].mean()), 1),
            "h2_full": core.rounded(float(gen["h2_full"].mean())),
            "h2_low": core.rounded(float(gen["h2_low"].mean())),
            "h2_narrow_full": core.rounded(float(gen["h2_narrow_full"].mean())),
            "h2_narrow_low": core.rounded(float(gen["h2_narrow_low"].mean())),
            "cor_gv_levels": core.rounded(float(gen["cor_gv_levels"].mean())),
            "seconds_total_mean": core.rounded(float(gen["seconds_total"].mean()), 1),
            "alphasimr": str(gen["alphasimr"].iloc[0]),
        },
        "designs": designs(des),
        "accuracy_by_class": by_class(acc, rng),
        "model_contrasts": contrasts(acc, rng),
        "class_contrasts": class_contrasts(acc, rng),
        "equation8": equation8(acc, gen, rng),
        "training_size": training_size(acc, rng),
    }
    path = core.write("03_accuracy.json", payload)
    tidy = full_training(acc)[["seed", "untested_frac", "trait", "model", "class", "n_train",
                               "n_test", "acc", "acc_bv"]]
    tidy.to_csv(core.RESULTS / "03_accuracy_tidy.csv", index=False, lineterminator="\n")
    print(f"wrote {path.name} from {payload['replicates']} replicates, "
          f"{len(payload['accuracy_by_class'])} class rows, {len(payload['model_contrasts'])} contrasts")


if __name__ == "__main__":
    main()
