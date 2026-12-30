"""Pool the replicates of the validation run and read them against the published study.

Reads analysis/results/technow/acc_*.csv and the two tables transcribed from Technow et al. (2014),
and writes results/13_technow.json. Nothing is drawn here.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "sim"))
import core  # noqa: E402

SEED = 20270102
BOOT = 4000
ROOT = Path(__file__).resolve().parents[1]
RUN = ROOT / "results" / "technow"
DATA = ROOT / "data"
CLASSES = ("T2", "T1", "T0")


def ci(values: np.ndarray, rng: np.random.Generator) -> dict:
    v = np.asarray([x for x in values if np.isfinite(x)], dtype=float)
    if v.size == 0:
        return {"mean": None, "lo": None, "hi": None, "n": 0}
    lo, hi = core.boot_ci(v, BOOT, rng) if v.size > 2 else (float("nan"), float("nan"))
    return {"mean": core.rounded(v.mean()), "lo": core.rounded(lo), "hi": core.rounded(hi),
            "sd": core.rounded(v.std(ddof=1) if v.size > 1 else float("nan")), "n": int(v.size)}


def main() -> None:
    acc = pd.concat([pd.read_csv(p) for p in sorted(RUN.glob("acc_*.csv"))], ignore_index=True)
    pub = pd.read_csv(DATA / "published_technow2014_accuracy.csv")
    des = pd.read_csv(DATA / "published_technow2014_design.csv")
    rng = core.rng_for(SEED)
    pubmap = {(r["class"], int(r["n_train"])): float(r["accuracy"]) for _, r in pub.iterrows()}

    rows = []
    for source in sorted(acc["source"].unique()):
        for model in sorted(acc["model"].unique()):
            for cls in CLASSES:
                for nt in sorted(acc["n_train"].unique()):
                    g = acc[(acc["source"] == source) & (acc["model"] == model)
                            & (acc["class"] == cls) & (acc["n_train"] == nt)]
                    if g.empty:
                        continue
                    s = ci(g["acc_published_rule"].to_numpy(), rng)
                    published = pubmap[(cls, int(nt))]
                    rows.append({
                        "founders": source, "model": model, "class": cls, "n_train": int(nt),
                        "accuracy_simulated": s,
                        "accuracy_true_scale": ci(g["acc_true"].to_numpy(), rng),
                        "accuracy_published": published,
                        "difference": core.rounded(s["mean"] - published)
                        if s["mean"] is not None else None,
                        "crosses_tested_mean": core.rounded(g["n"].mean(), 1),
                    })

    cal = []
    for source in sorted(acc["source"].unique()):
        g = acc[acc["source"] == source]
        cal.append({
            "founders": source,
            "degree_of_dominance": core.rounded(float(g["meanDD"].mean())),
            "degree_of_dominance_values": sorted(set(float(x) for x in g["meanDD"])),
            "sca_share": ci(g.groupby("seed")["sca_share"].first().to_numpy(), rng),
            "relatedness_within_pool": ci(g.groupby("seed")["relatedness"].first().to_numpy(), rng),
        })

    # how far the simulation is from the published study at the largest training set
    gap = []
    nt = int(acc["n_train"].max())
    for source in sorted(acc["source"].unique()):
        for cls in CLASSES:
            r = [x for x in rows if x["founders"] == source and x["model"] == "additive"
                 and x["class"] == cls and x["n_train"] == nt]
            if r:
                gap.append({"founders": source, "class": cls, "n_train": nt,
                            "simulated": r[0]["accuracy_simulated"]["mean"],
                            "published": r[0]["accuracy_published"],
                            "difference": r[0]["difference"]})

    payload = {
        "stage": "13_technow",
        "seed": SEED,
        "replicates": int(acc["seed"].nunique()),
        "seconds_per_replicate": core.rounded(float(acc.groupby("seed")["seconds"].first().mean()), 1),
        "published": {r["parameter"]: float(r["value"]) for _, r in des.iterrows()},
        "published_sca_share": core.rounded(
            float(des.set_index("parameter").loc["variance_sca", "value"])
            / float(des.set_index("parameter").loc[
                ["variance_dent_gca", "variance_flint_gca", "variance_sca"], "value"].astype(float).sum())),
        "calibration": cal,
        "rows": rows,
        "gap_at_largest_training": gap,
    }
    path = core.write("13_technow.json", payload)
    print(f"wrote {path.name} from {payload['replicates']} replicates, {len(rows)} rows")


if __name__ == "__main__":
    main()
