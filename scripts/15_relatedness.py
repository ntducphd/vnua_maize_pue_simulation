"""Pool the two founder sources of Experiments 2 and 3 and compare them class by class.

Reads results/hybrids (founders drawn from the coalescent simulation) and results/hybrids_elite
(each pool descended from a few ancestors), and writes results/15_relatedness.json: the mean
relatedness within a pool, the accuracy for the breeding value in every cell of the design, and the
difference between the two sources taken within a replicate, since the two trees share their seeds.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "sim"))
import core  # noqa: E402

SEED = 20261230
BOOT = 4000
RES = Path(__file__).resolve().parents[1] / "results"
TREES = (("coalescent", RES / "hybrids"), ("elite", RES / "hybrids_elite"))
CLASSES = ("T2", "T1", "T0")
MODELS = ("GCA", "A", "AD")
FRAC = 0.25
TRAIT = 2
MODEL = "A"


def ci(values: np.ndarray, rng: np.random.Generator) -> dict:
    v = np.asarray([x for x in values if np.isfinite(x)], dtype=float)
    if v.size == 0:
        return {"mean": None, "lo": None, "hi": None, "sd": None, "n": 0}
    lo, hi = core.boot_ci(v, BOOT, rng) if v.size > 2 else (float("nan"), float("nan"))
    return {"mean": core.rounded(v.mean()), "lo": core.rounded(lo), "hi": core.rounded(hi),
            "sd": core.rounded(v.std(ddof=1) if v.size > 1 else float("nan")), "n": int(v.size)}


def main() -> None:
    rng = np.random.default_rng(SEED)
    out: dict = {"stage": "15_relatedness", "seed": SEED, "founder_sources": [], "classes": []}
    for tag, folder in TREES:
        acc = pd.concat([pd.read_csv(p) for p in sorted(folder.glob("acc_*.csv"))],
                        ignore_index=True)
        gen = pd.concat([pd.read_csv(p) for p in sorted(folder.glob("genome_*.csv"))],
                        ignore_index=True)
        rel = np.concatenate([gen["relatedness_pool_a"].to_numpy(),
                              gen["relatedness_pool_b"].to_numpy()])
        out["founder_sources"].append({
            "founders": tag, "replicates": int(gen["seed"].nunique()),
            "relatedness": ci(rel, rng),
            "me_pool": core.rounded(float(gen[["me_pool_a", "me_pool_b"]].to_numpy().mean()), 1),
            "me_hybrids": core.rounded(float(gen["me_hybrids"].mean()), 1),
        })
        top = acc.groupby(["seed", "untested_frac", "trait"])["n_train"].transform("max")
        full = acc[acc["n_train"] == top]
        for uf in sorted(full["untested_frac"].unique()):
            for trait in (1, 2):
                for model in MODELS:
                    for cls in CLASSES:
                        sub = full[(full["untested_frac"] == uf) & (full["trait"] == trait)
                                   & (full["model"] == model) & (full["class"] == cls)]
                        out["classes"].append({
                            "founders": tag, "untested_frac": float(uf), "trait": int(trait),
                            "model": model, "class": cls,
                            "acc_bv": ci(sub["acc_bv"].to_numpy(), rng),
                            "n_test_mean": core.rounded(sub["n_test"].mean(), 1) if len(sub) else None,
                            "replicates_without_ranking": int((~np.isfinite(sub["acc"])).sum()),
                        })
    # the difference between the two founder sources, replicate by replicate, since the two trees
    # share their seeds
    acc_by = {}
    for tag, folder in TREES:
        acc = pd.concat([pd.read_csv(p) for p in sorted(folder.glob("acc_*.csv"))],
                        ignore_index=True)
        top = acc.groupby(["seed", "untested_frac", "trait"])["n_train"].transform("max")
        acc_by[tag] = acc[acc["n_train"] == top]
    for uf in sorted(acc_by["coalescent"]["untested_frac"].unique()):
        for trait in (1, 2):
            for model in MODELS:
                for cls in CLASSES:
                    pair = {}
                    for tag in ("coalescent", "elite"):
                        f = acc_by[tag]
                        sub = f[(f["untested_frac"] == uf) & (f["trait"] == trait)
                                & (f["model"] == model) & (f["class"] == cls)]
                        pair[tag] = sub.set_index("seed")["acc_bv"]
                    common = sorted(set(pair["coalescent"].index) & set(pair["elite"].index))
                    d = (pair["elite"].loc[common] - pair["coalescent"].loc[common]).to_numpy()
                    out.setdefault("differences", []).append({
                        "untested_frac": float(uf), "trait": int(trait), "model": model,
                        "class": cls, "contrast": "elite - coalescent", "difference": ci(d, rng)})
    (RES / "15_relatedness.json").write_text(json.dumps(out, indent=1), encoding="utf8")
    for r in out["founder_sources"]:
        print(f"{r['founders']}: {r['replicates']} replicates, relatedness "
              f"{r['relatedness']['mean']:.3f}, Me pool {r['me_pool']:.0f}")
    for r in out["classes"]:
        if r["untested_frac"] != FRAC or r["trait"] != TRAIT or r["model"] != MODEL:
            continue
        m = r["acc_bv"]["mean"]
        print(f"  {r['founders']} {r['class']}: {m if m is None else round(m, 3)}")
    print(f"  {len(out['classes'])} cells, {len(out['differences'])} paired differences")


if __name__ == "__main__":
    main()
