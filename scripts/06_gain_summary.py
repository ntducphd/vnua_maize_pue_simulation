"""Pool the replicates of E5 and read them against Eq. (9).

For every cycle the engine wrote the realised change in hybrid performance and the three terms of
the breeder's equation measured on that cycle: the selection intensity applied to the prediction,
the accuracy of the prediction against the true testcross value, and the standard deviation of that
value. This stage compares the two, cycle by cycle and cumulatively.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "sim"))
import core  # noqa: E402

SEED = 20270102
BOOT = 4000
GAIN = Path(__file__).resolve().parents[1] / "results" / "gain"
ENGINE = Path(__file__).resolve().parent / "05_gain.R"


def settings() -> dict:
    """The constants of the engine, read from the engine itself."""
    text = ENGINE.read_text(encoding="utf-8")
    want = {"cycles": "nCycles", "candidates_per_pool": "nCandidates", "selected_per_pool": "nSelect",
            "testcrosses": "nTestCross", "testers": "nTester", "reference_crosses": "nReference",
            "parents_per_pool": "nPool"}
    out = {}
    for key, name in want.items():
        m = re.search(rf"^cfg\${name} *<- *(\d+)", text, re.M)
        if m:
            out[key] = int(m.group(1))
    return out


def main() -> None:
    files = sorted(GAIN.glob("gain_*.csv"))
    df = pd.concat([pd.read_csv(p) for p in files], ignore_index=True)
    rng = core.rng_for(SEED)
    rows = []
    for cycle, g in df.groupby("cycle"):
        realised = g["realised_gain"].to_numpy(dtype=float)
        expected = g["expected_gain"].to_numpy(dtype=float)
        ratio = realised / np.where(expected != 0, expected, np.nan)
        lo, hi = core.boot_ci(realised, BOOT, rng)
        rlo, rhi = core.boot_ci(ratio[np.isfinite(ratio)], BOOT, rng)
        rows.append({
            "cycle": int(cycle),
            "replicates": int(len(g)),
            "accuracy": core.rounded(float(np.mean([g["acc_A"].mean(), g["acc_B"].mean()]))),
            "h2_cycle": core.rounded(float(g["h2_cycle"].mean())),
            "records": core.rounded(float(g["n_records"].mean()), 1),
            "intensity": core.rounded(float(np.mean([g["i_A"].mean(), g["i_B"].mean()]))),
            "sd_testcross": core.rounded(float(np.mean([g["sd_testcross_A"].mean(),
                                                        g["sd_testcross_B"].mean()]))),
            "records": int(g["n_records"].mean()),
            "gain_realised": core.rounded(float(realised.mean())),
            "gain_realised_lo": core.rounded(lo), "gain_realised_hi": core.rounded(hi),
            "gain_equation9": core.rounded(float(expected.mean())),
            "ratio_realised_to_equation9": core.rounded(float(np.nanmean(ratio))),
            "ratio_lo": core.rounded(rlo), "ratio_hi": core.rounded(rhi),
            # Monte Carlo standard error of the mean over replicates, which is what the
            # reporting guidance for simulation studies asks to be shown beside an estimate
            "gain_mcse": core.rounded(float(realised.std(ddof=1) / np.sqrt(len(realised))), 4),
            "ratio_mcse": core.rounded(float(np.nanstd(ratio, ddof=1)
                                             / np.sqrt(np.isfinite(ratio).sum())), 4),
        })

    per_rep = df.groupby("seed").agg(
        realised=("realised_gain", "sum"), expected=("expected_gain", "sum")).reset_index()
    cum_ratio = (per_rep["realised"] / per_rep["expected"]).to_numpy()
    clo, chi = core.boot_ci(cum_ratio, BOOT, rng)
    first = df[df["cycle"] == 1]
    last = df[df["cycle"] == df["cycle"].max()]
    payload = {
        "stage": "06_gain_summary",
        "seed": SEED,
        "replicates": int(df["seed"].nunique()),
        "cycles": int(df["cycle"].max()),
        "settings": settings(),
        "per_cycle": rows,
        "cumulative": {
            "realised": core.rounded(float(per_rep["realised"].mean())),
            "equation9": core.rounded(float(per_rep["expected"].mean())),
            "ratio": core.rounded(float(cum_ratio.mean())),
            "ratio_lo": core.rounded(clo), "ratio_hi": core.rounded(chi),
            "ratio_mcse": core.rounded(float(cum_ratio.std(ddof=1)
                                             / np.sqrt(len(cum_ratio))), 4),
        },
        "decline": {
            "sd_testcross_first": core.rounded(float(np.mean(
                [first["sd_testcross_A"].mean(), first["sd_testcross_B"].mean()]))),
            "sd_testcross_last": core.rounded(float(np.mean(
                [last["sd_testcross_A"].mean(), last["sd_testcross_B"].mean()]))),
            "accuracy_first": core.rounded(float(np.mean([first["acc_A"].mean(), first["acc_B"].mean()]))),
            "accuracy_last": core.rounded(float(np.mean([last["acc_A"].mean(), last["acc_B"].mean()]))),
            "h2_first": core.rounded(float(first["h2_cycle"].mean())),
            "h2_last": core.rounded(float(last["h2_cycle"].mean())),
            "level_first": core.rounded(float(first["level_before"].mean())),
            "level_last": core.rounded(float(last["level_after"].mean())),
            "seconds_per_replicate": core.rounded(float(df.groupby("seed")["seconds"].max().mean()), 1),
        },
    }
    path = core.write("06_gain.json", payload)
    df.to_csv(core.RESULTS / "06_gain_tidy.csv", index=False, lineterminator="\n")
    print(f"wrote {path.name} from {payload['replicates']} replicates over {payload['cycles']} cycles; "
          f"cumulative ratio {payload['cumulative']['ratio']}")


if __name__ == "__main__":
    main()
