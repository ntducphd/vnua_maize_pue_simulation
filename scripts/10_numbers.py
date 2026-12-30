"""Collect every number the manuscript prints into results/numbers.json.

Each key carries the value and the text the manuscript prints for it, so a quoted number
cannot drift from the stage that produced it. Keys missing here stop the build.

Usage: python analysis/scripts/10_numbers.py
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "sim"))
import core  # noqa: E402

RES = ROOT / "results"
SCR = ROOT / "scripts"
N: dict[str, dict] = {}


MINUS = "\u2212"


def put(key: str, value, text: str | None = None) -> None:
    if key in N:
        raise SystemExit(f"duplicate key: {key}")
    printed = text if text is not None else str(value)
    # a printed negative carries a true minus sign, which Word does not break a line after
    N[key] = {"value": value, "text": printed.replace("-", MINUS)}


def f2(x) -> str:
    return f"{float(x):.2f}"


def f3(x) -> str:
    return f"{float(x):.3f}"


def pc(x) -> str:
    return f"{round(float(x) * 100):d}%"


def pc1(x) -> str:
    return f"{float(x) * 100:.1f}%"


def ci(d, dec: int = 3) -> str:
    if d.get('mean') is None:
        return 'not estimable'
    fmt = f"{{:.{dec}f}}"
    if d.get('lo') is None:
        return fmt.format(d['mean'])
    return f"{fmt.format(d['mean'])} ({fmt.format(d['lo'])} to {fmt.format(d['hi'])})"


# ---------------------------------------------------------------- experiment 1
E1 = json.loads((RES / "01_indirect.json").read_text(encoding="utf-8"))
S = E1["settings"]
put("e1_entries", S["entries"])
put("e1_trials", S["reps_part_a"], f"{S['reps_part_a']:,}".replace(",", "\u00a0"))
put("e1_trials_b", S["reps_part_b"])
put("e1_h2_image", S["h2_image"], f2(S["h2_image"]))
put("e1_h2_yield", S["h2_yield"], f2(S["h2_yield"]))
put("e1_selected", S["selected"], pc(S["selected"]))
put("e1_intensity", E1["part_a_shared_error"]["selection_intensity"],
    f2(E1["part_a_shared_error"]["selection_intensity"]))

A = {(r["r_g"], r["r_e"], r["same_plot"]): r for r in E1["part_a_shared_error"]["rows"]}


def a_put(prefix: str, rg: float, re: float, same: bool) -> None:
    r = A[(rg, re, same)]
    put(f"{prefix}_robs", r["r_xy_observed"], f3(r["r_xy_observed"]))
    put(f"{prefix}_rexp", r["r_xy_expected"], f3(r["r_xy_expected"]))
    put(f"{prefix}_realised", r["ratio_realised"], f3(r["ratio_realised"]))
    put(f"{prefix}_eq7", r["ratio_equation7"], f3(r["ratio_equation7"]))
    put(f"{prefix}_naive", r["ratio_from_phenotypic_r"], f3(r["ratio_from_phenotypic_r"]))


a_put("e1_null_same", 0.0, 0.6, True)      # no genetic correlation, shared plot error
a_put("e1_null_sep", 0.0, 0.6, False)
a_put("e1_mid_same", 0.5, 0.6, True)       # moderate genetic correlation, shared plot error
a_put("e1_mid_sep", 0.5, 0.6, False)
a_put("e1_low_same", 0.3, 0.0, True)
a_put("e1_high_same", 0.7, 0.0, True)
put("e1_max_gap_eq6", max(abs(r["r_xy_observed"] - r["r_xy_expected"])
                          for r in E1["part_a_shared_error"]["rows"]),
    f3(max(abs(r["r_xy_observed"] - r["r_xy_expected"])
           for r in E1["part_a_shared_error"]["rows"])))
put("e1_max_gap_eq7", max(abs(r["ratio_realised"] - r["ratio_equation7"])
                          for r in E1["part_a_shared_error"]["rows"] if r["r_g"] > 0),
    f3(max(abs(r["ratio_realised"] - r["ratio_equation7"])
           for r in E1["part_a_shared_error"]["rows"] if r["r_g"] > 0)))

B = {(r["sigma_C"], r["sigma_obs"], r["flights"]): r for r in E1["part_b_flights"]["rows"]}
put("e1_days", S["days"])
put("e1_first_flight", S["first_flight"])
put("e1_last_flight", S["last_flight"])
put("e1_rg_rate", S["rg_rate_yield"], f2(S["rg_rate_yield"]))
put("e1_rg_ceiling", S["rg_ceiling_yield"], f2(S["rg_ceiling_yield"]))
for sc, tag in ((0.05, "quiet"), (0.15, "rough")):
    for fl in (1, 3, 5, 8):
        r = B[(sc, 0.01, fl)]
        put(f"e1_{tag}_f{fl}_bv", r["acc_breeding_value"], f3(r["acc_breeding_value"]))
        put(f"e1_{tag}_f{fl}_index", r["acc_index"], f3(r["acc_index"]))
        put(f"e1_{tag}_f{fl}_rate", r["acc_rate"], f3(r["acc_rate"]))
        put(f"e1_{tag}_f{fl}_ceil", r["acc_ceiling"], f3(r["acc_ceiling"]))
        put(f"e1_{tag}_f{fl}_khat", r["acc_ceiling_estimate"], f3(r["acc_ceiling_estimate"]))
        put(f"e1_{tag}_f{fl}_both", r["acc_index_with_late_image"],
            f3(r["acc_index_with_late_image"]))
        put(f"e1_{tag}_f{fl}_gain", r["gain_over_late_image"], f3(r["gain_over_late_image"]))
        put(f"e1_{tag}_f{fl}_gain_se", r["gain_over_late_image_se"],
            f"{r['gain_over_late_image_se']:.4f}")
        n = B[(sc, 0.03, fl)]
        put(f"e1_{tag}_noisy_f{fl}_both", n["acc_index_with_late_image"],
            f3(n["acc_index_with_late_image"]))
        put(f"e1_{tag}_noisy_f{fl}_gain", n["gain_over_late_image"],
            f3(n["gain_over_late_image"]))
# The two grids of Experiment 1 are read from the stage that runs it, so the methods cannot drift
# from the code; `mid` is the cell the results quote.
E1SRC = (SCR / "01_indirect.py").read_text(encoding="utf-8")


def grid(name: str) -> tuple[float, ...]:
    m = re.search(rf"^{name} = \(([^)]*)\)", E1SRC, re.M)
    if not m:
        raise SystemExit(f"{name} is not in 01_indirect.py")
    return tuple(float(x) for x in m.group(1).split(",") if x.strip())


def grid_text(g: tuple[float, ...]) -> str:
    s = [f"{x:g}" for x in g]
    return ", ".join(s[:-1]) + " and " + s[-1]


_rg, _re = grid("RG_GRID"), grid("RE_GRID")
put("e1_rg_levels", len(_rg), grid_text(_rg))
put("e1_re_levels", len(_re), grid_text(_re))
put("e1_rg_mid", _rg[2], f"{_rg[2]:g}")
put("e1_re_mid", _re[-1], f"{_re[-1]:g}")
put("e1_sigma_c_quiet", 0.05, "0.05")
put("e1_sigma_c_rough", 0.15, "0.15")
put("e1_sigma_obs_low", 0.01, "0.01")
put("e1_sigma_obs_high", 0.03, "0.03")

# ---------------------------------------------------------------- experiments 2 and 3
# The settings of the engine are read from the engine, so the methods cannot drift from the code.
CFG = (ROOT / "sim" / "hybrids.R").read_text(encoding="utf-8")
CFG = CFG[CFG.index("config_default"):CFG.index("nThreads")]


def cfg(name: str) -> str:
    m = re.search(rf"\b{name} *= *c?\(?([^,)\n]+)", CFG)
    if not m:
        raise SystemExit(f"{name} is not in config_default()")
    return m.group(1).strip()


put("e3_pool", int(float(cfg("nPool"))))
put("e3_parents", 2 * int(float(cfg("nPool"))))
put("e3_chr", int(float(cfg("nChr"))))
put("e3_segsites", int(float(cfg("segSites"))))
put("e3_qtl", int(float(cfg("nQtlPerChr"))))
put("e3_snp", int(float(cfg("nSnpPerChr"))))
put("e3_snp_total", int(float(cfg("nSnpPerChr"))) * int(float(cfg("nChr"))),
    f'{int(float(cfg("nSnpPerChr"))) * int(float(cfg("nChr"))):,}'.replace(",", "\u00a0"))
put("e3_cross", int(float(cfg("nCross"))))
put("e3_meandd", float(cfg("meanDD")), f2(float(cfg("meanDD"))))
put("e3_holdout", float(cfg("holdoutFrac")), pc(float(cfg("holdoutFrac"))))
put("e3_cor_a", float(cfg("corA")), f2(float(cfg("corA"))))
H2SET = [float(x) for x in re.findall(r"[0-9.]+",
                                     re.search(r"\bh2 *= *c\(([^)]*)\)", CFG).group(1))]
put("e3_h2_full_set", H2SET[0], f2(H2SET[0]))
put("e3_h2_low_set", H2SET[1], f2(H2SET[1]))

E3 = json.loads((RES / "03_accuracy.json").read_text(encoding="utf-8"))
G = E3["genome"]
_unt = sorted({d["untested_frac"] for d in E3["designs"]})
put("e3_untested_levels", _unt,
    ", ".join(pc(x) for x in _unt[:-1]) + f" or {pc(_unt[-1])}")
put("e3_reps", E3["replicates"])
put("e3_alphasimr", G["alphasimr"])
put("e3_me_hybrids", G["me_hybrids"], f"{G['me_hybrids']:.1f}")
put("e3_me_pool", G["me_pool_mean"], f"{G['me_pool_mean']:.1f}")
put("e3_map", G["map_morgan"], f"{G['map_morgan']:.0f}")
put("e3_h2_full", G["h2_full"], f2(G["h2_full"]))
put("e3_h2_low", G["h2_low"], f2(G["h2_low"]))
put("e3_cor_levels", G["cor_gv_levels"], f2(G["cor_gv_levels"]))
put("e3_seconds", G["seconds_total_mean"], f"{G['seconds_total_mean']:.0f}")
# what a replicate actually realised, which is not what the engine was asked for
GEN = pd.read_csv(RES / "hybrids" / "genome_all.csv") if (RES / "hybrids" / "genome_all.csv").exists() \
    else pd.concat([pd.read_csv(q) for q in sorted((RES / "hybrids").glob("genome_*.csv"))],
                   ignore_index=True)
for col, tag in (("h2_full", "e3_h2_full"), ("h2_low", "e3_h2_low"),
                 ("cor_gv_levels", "e3_cor_levels")):
    put(f"{tag}_range", [core.rounded(GEN[col].min()), core.rounded(GEN[col].max())],
        f"{GEN[col].min():.2f} to {GEN[col].max():.2f}")

D = {d["untested_frac"]: d for d in E3["designs"]}
for frac in (0.10, 0.25, 0.40):
    d = D[frac]
    tag = f"d{int(frac * 100)}"
    put(f"e3_{tag}_out", d["parents_out_per_pool"], f"{d['parents_out_per_pool']:.0f}")
    for cls in ("T2", "T1", "T0"):
        put(f"e3_{tag}_n{cls}", d[f"n_{cls}"], f"{d[f'n_{cls}']:.1f}")
    put(f"e3_{tag}_train", d["train_available"], f"{d['train_available']:.0f}")

ACC = {(r["untested_frac"], r["trait"], r["model"], r["class"]): r
       for r in E3["accuracy_by_class"]}
for trait, ttag in ((1, "full"), (2, "low")):
    for cls in ("T2", "T1", "T0"):
        for model, mtag in (("GCA", "gca"), ("A", "a"), ("AD", "ad")):
            r = ACC[(0.25, trait, model, cls)]
            put(f"e3_{ttag}_{mtag}_{cls}", r["acc_bv"]["mean"], ci(r["acc_bv"]))
            if r["acc_bv"]["mean"] is not None:
                put(f"e3_{ttag}_{mtag}_{cls}_mean", r["acc_bv"]["mean"], f3(r["acc_bv"]["mean"]))
            if r["replicates_without_ranking"]:
                put(f"e3_{ttag}_{mtag}_{cls}_flat", r["replicates_without_ranking"],
                    str(r["replicates_without_ranking"]))
            put(f"e3_{ttag}_{mtag}_{cls}_ntest", r["n_test_mean"], f"{r['n_test_mean']:.0f}")

TR = {(r["trait"], r["class"], r["step"]): r for r in E3["training_size"]}
for trait, ttag in ((1, "full"), (2, "low")):
    for cls in ("T2", "T1", "T0"):
        for step in (1, 2, 3, 4):
            r = TR[(trait, cls, step)]
            put(f"e3_train{step}_{ttag}_{cls}", r["acc_bv"]["mean"], ci(r["acc_bv"]))
            if r["acc_bv"]["mean"] is not None:
                put(f"e3_train{step}_{ttag}_{cls}_mean", r["acc_bv"]["mean"], f3(r["acc_bv"]["mean"]))
for step in (1, 2, 3, 4):
    r = TR[(2, "T1", step)]
    put(f"e3_train{step}_n", r["n_train_mean"], f"{r['n_train_mean']:.0f}")

CON = {(r["untested_frac"], r["trait"], r["contrast"], r["class"]): r for r in E3["model_contrasts"]}
for frac in (0.10, 0.25):
    for trait, ttag in ((1, "full"), (2, "low")):
        for cls in ("T2", "T1"):
            for con, ctag in (("A - GCA", "markers"), ("AD - A", "dominance")):
                r = CON.get((frac, trait, con, cls))
                if r is None:
                    continue
                put(f"e3_c{int(frac * 100)}_{ttag}_{ctag}_{cls}", r["mean"], ci(r))

# The breeding value is the scale the paper reads the equation on, so its two readings carry the
# plain keys; the performance of the cross is carried beside them under its own.
for v in E3["equation8"]["variants"]:
    tag = ("" if v["scale"] == "breeding value" else "perf_") + v["segments"]
    su = v["summary"]
    put(f"e3_eq8_{tag}_ratio", su["ratio_mean"],
        f"{su['ratio_mean']:.2f} ({su['ratio_lo']:.2f} to {su['ratio_hi']:.2f})")
    put(f"e3_eq8_{tag}_ratio_mean", su["ratio_mean"], f2(su["ratio_mean"]))
    put(f"e3_eq8_{tag}_slope", su["slope_through_origin"], f2(su["slope_through_origin"]))
    put(f"e3_eq8_{tag}_me", su["me_implied_median_of_cells"],
        f"{su['me_implied_median_of_cells']:.0f}")
    put(f"e3_eq8_{tag}_cells", su["cells"], str(su["cells"]))
    put(f"e3_eq8_{tag}_below_one", su["cells_below_one"], str(su["cells_below_one"]))
    put(f"e3_eq8_{tag}_reps", su["replicates"], str(su["replicates"]))

CLS = {(r["untested_frac"], r["trait"], r["model"], r["contrast"]): r
       for r in E3["class_contrasts"]}
for trait, ttag in ((1, "full"), (2, "low")):
    for con, ctag in (("T2 - T1", "T2_T1"), ("T1 - T0", "T1_T0"), ("T2 - T0", "T2_T0")):
        r = CLS.get((0.25, trait, "A", con))
        if r is None or r["mean"] is None:
            continue
        put(f"e3_d25_{ttag}_a_{ctag}", r["mean"], ci(r))

# ---------------------------------------------------------------- experiment 4
E4 = json.loads((RES / "04_power.json").read_text(encoding="utf-8"))
P = E4["settings"]
put("e4_trials", P["trials"], f"{P['trials']:,}".replace(",", "\u00a0"))
put("e4_crosses", P["crosses"])
put("e4_parents", P["parents_per_pool"] * 2)
put("e4_base", P["accuracy_base"], f2(P["accuracy_base"]))
put("e4_h2", P["h2_plot"], f2(P["h2_plot"]))
put("e4_alpha", P["alpha"], f2(P["alpha"]))
put("e4_alpha_pc", P["alpha"], pc(P["alpha"]))
put("e4_sca_share", P["sca_share"], f2(P["sca_share"]))
put("e4_margin_max", max(P["margins"]), f2(max(P["margins"])))
# the levels of the design, so that the text names them from the file that ran them
put("e4_margin_step", P["margins"][1] - P["margins"][0], f2(P["margins"][1] - P["margins"][0]))
put("e4_r23_levels", P["r23_grid"],
    ", ".join(f2(x) for x in P["r23_grid"][:-1]) + f" or {f2(P['r23_grid'][-1])}")
put("e4_r23_mid", P["r23_grid"][len(P["r23_grid"]) // 2], f2(P["r23_grid"][len(P["r23_grid"]) // 2]))
put("e4_plots_levels", P["plots_grid"],
    " or ".join(str(x) for x in P["plots_grid"]))
put("e4_parent_error_share", P["parental_error_share"], f2(P["parental_error_share"]))
put("e4_parental_error", P["parental_error_share"], f2(P["parental_error_share"]))

R4 = {(r["plots"], r["r23_target"], r["margin"], r["shared_parents"]): r for r in E4["rows"]}
for plots in (1, 4):
    sub = [r for r in E4["rows"] if r["plots"] == plots and r["shared_parents"]]
    eff = [r["effective_hybrids"] for r in sub if r["effective_hybrids"] is not None]
    put(f"e4_eff{plots}_lo", min(eff), f"{min(eff):.0f}")
    put(f"e4_eff{plots}_hi", max(eff), f"{max(eff):.0f}")
    ind = [r["effective_hybrids"] for r in E4["rows"]
           if r["plots"] == plots and not r["shared_parents"] and r["effective_hybrids"] is not None]
    put(f"e4_eff{plots}_ind_lo", min(ind), f"{min(ind):.0f}")
    put(f"e4_eff{plots}_ind_hi", max(ind), f"{max(ind):.0f}")
    put(f"e4_ceiling{plots}", R4[(plots, 0.6, 0.0, True)]["ceiling"],
        f3(R4[(plots, 0.6, 0.0, True)]["ceiling"]))
for r23 in (0.3, 0.6, 0.85):
    put(f"e4_power10_r{int(r23 * 100)}", R4[(4, r23, 0.10, True)]["rejection_rate"],
        f2(R4[(4, r23, 0.10, True)]["rejection_rate"]))
    put(f"e4_power10_r{int(r23 * 100)}_ind", R4[(4, r23, 0.10, False)]["rejection_rate"],
        f2(R4[(4, r23, 0.10, False)]["rejection_rate"]))
    put(f"e4_size_r{int(r23 * 100)}", R4[(4, r23, 0.0, True)]["rejection_rate"],
        f3(R4[(4, r23, 0.0, True)]["rejection_rate"]))
    put(f"e4_size_r{int(r23 * 100)}_pc", R4[(4, r23, 0.0, True)]["rejection_rate"],
        pc1(R4[(4, r23, 0.0, True)]["rejection_rate"]))
    put(f"e4_size_r{int(r23 * 100)}_ind", R4[(4, r23, 0.0, False)]["rejection_rate"],
        f3(R4[(4, r23, 0.0, False)]["rejection_rate"]))
    put(f"e4_size1_r{int(r23 * 100)}", R4[(1, r23, 0.0, True)]["rejection_rate"],
        f3(R4[(1, r23, 0.0, True)]["rejection_rate"]))
    put(f"e4_size1_r{int(r23 * 100)}_pc", R4[(1, r23, 0.0, True)]["rejection_rate"],
        pc1(R4[(1, r23, 0.0, True)]["rejection_rate"]))

M4 = {(m["plots"], m["r23_target"], m["shared_parents"]): m for m in E4["margin_for_power"]}
for plots in (1, 4):
    for r23 in (0.3, 0.6, 0.85):
        m = M4[(plots, r23, True)]
        key = f"e4_margin80_p{plots}_r{int(r23 * 100)}"
        if m["margin_for_80pc_power"] is None:
            put(key, None, f"above {f2(m['largest_margin_tested'])}")
        else:
            put(key, m["margin_for_80pc_power"], f2(m["margin_for_80pc_power"]))

BT = {(b["margin"], b["shared_parents"]): b for b in E4["parent_block_test"]}
for margin in (0.0, 0.20):
    tag = "null" if margin == 0.0 else "alt"
    for shared, stag in ((True, "shared"), (False, "ind")):
        b = BT[(margin, shared)]
        for key, ktag in (("rejection_williams", "williams"),
                          ("rejection_two_way_jackknife", "two_way"),
                          ("rejection_one_way_jackknife", "one_way")):
            put(f"e4_{tag}_{stag}_{ktag}", b[key], f3(b[key]))
put("e4_block_trials", BT[(0.0, True)]["trials"],
    f"{BT[(0.0, True)]['trials']:,}".replace(",", "\u00a0"))
put("e4_power10_two_way", BT[(0.10, True)]["rejection_two_way_jackknife"],
    f2(BT[(0.10, True)]["rejection_two_way_jackknife"]))
put("e4_power10_williams_block", BT[(0.10, True)]["rejection_williams"],
    f2(BT[(0.10, True)]["rejection_williams"]))


def margin_at(power: float, key: str) -> float | None:
    """The margin at which a test of the parent blocks first reaches a given power."""
    pts = sorted(((b["margin"], b[key]) for b in E4["parent_block_test"] if b["shared_parents"]))
    for (m0, p0), (m1, p1) in zip(pts, pts[1:]):
        if p0 < power <= p1:
            return m0 + (m1 - m0) * (power - p0) / (p1 - p0)
    return None


for ktag, key in (("two_way", "rejection_two_way_jackknife"),
                  ("williams", "rejection_williams")):
    m = margin_at(0.80, key)
    put(f"e4_margin80_block_{ktag}", m, f2(m) if m is not None else "above 0.20")

# ---------------------------------------------------------------- experiment 5
gain = RES / "06_gain.json"
if gain.exists():
    E5 = json.loads(gain.read_text(encoding="utf-8"))
    S5 = E5["settings"]
    put("e5_reps", E5["replicates"])
    put("e5_cycles", E5["cycles"])
    put("e5_candidates", S5["candidates_per_pool"])
    put("e5_selected", S5["selected_per_pool"])
    put("e5_testcrosses", S5["testcrosses"])
    put("e5_testers", S5["testers"])
    put("e5_reference", S5["reference_crosses"])
    # the selection intensity an infinite population would give at the same selected fraction, so
    # that the intensity Eq. (6) is read at can be compared with the one the cycle realised
    from scipy.stats import norm as _norm           # noqa: E402  (used only here)
    _p = S5["selected_per_pool"] / S5["candidates_per_pool"]
    put("e5_intensity_inf", float(_norm.pdf(_norm.ppf(1 - _p)) / _p),
        f"{_norm.pdf(_norm.ppf(1 - _p)) / _p:.2f}")
    CY = {r["cycle"]: r for r in E5["per_cycle"]}
    for c in (1, 5, 10):
        r = CY[c]
        put(f"e5_c{c}_realised", r["gain_realised"],
            f"{r['gain_realised']:.2f} ({r['gain_realised_lo']:.2f} to {r['gain_realised_hi']:.2f})")
        put(f"e5_c{c}_realised_mean", r["gain_realised"], f2(r["gain_realised"]))
        put(f"e5_c{c}_expected", r["gain_equation9"], f2(r["gain_equation9"]))
        put(f"e5_c{c}_ratio", r["ratio_realised_to_equation9"],
            f"{r['ratio_realised_to_equation9']:.2f} ({r['ratio_lo']:.2f} to {r['ratio_hi']:.2f})")
        put(f"e5_c{c}_ratio_mean", r["ratio_realised_to_equation9"],
            f2(r["ratio_realised_to_equation9"]))
        put(f"e5_c{c}_accuracy", r["accuracy"], f2(r["accuracy"]))
        put(f"e5_c{c}_intensity", r["intensity"], f2(r["intensity"]))
        put(f"e5_c{c}_sd", r["sd_testcross"], f2(r["sd_testcross"]))
    cum = E5["cumulative"]
    put("e5_cum_realised", cum["realised"], f2(cum["realised"]))
    put("e5_cum_expected", cum["equation9"], f2(cum["equation9"]))
    put("e5_cum_ratio", cum["ratio"], f"{cum['ratio']:.2f} ({cum['ratio_lo']:.2f} to {cum['ratio_hi']:.2f})")
    put("e5_cum_ratio_mean", cum["ratio"], f2(cum["ratio"]))
    ratios = [r["ratio_realised_to_equation9"] for r in E5["per_cycle"]]
    put("e5_ratio_min", min(ratios), f2(min(ratios)))
    put("e5_ratio_max", max(ratios), f2(max(ratios)))
    dec = E5["decline"]
    put("e5_level_first", dec["level_first"], f2(dec["level_first"]))
    put("e5_level_last", dec["level_last"], f2(dec["level_last"]))
    put("e5_sd_first", dec["sd_testcross_first"], f2(dec["sd_testcross_first"]))
    put("e5_sd_last", dec["sd_testcross_last"], f2(dec["sd_testcross_last"]))
    put("e5_acc_first", dec["accuracy_first"], f2(dec["accuracy_first"]))
    put("e5_acc_last", dec["accuracy_last"], f2(dec["accuracy_last"]))
    put("e5_seconds", dec["seconds_per_replicate"], f"{dec['seconds_per_replicate']:.0f}")
    put("e5_h2_first", dec["h2_first"], f3(dec["h2_first"]))
    put("e5_h2_last", dec["h2_last"], f3(dec["h2_last"]))
    put("e5_records_first", E5["per_cycle"][0]["records"], f"{E5['per_cycle'][0]['records']:.0f}")
    put("e5_records_last", E5["per_cycle"][-1]["records"],
        f"{E5['per_cycle'][-1]['records']:,.0f}".replace(",", "\u00a0"))
    put("e5_c10_intensity_only", E5["per_cycle"][-1]["intensity"],
        f2(E5["per_cycle"][-1]["intensity"]))

# ------------------------------------------------ how alike the lines of a pool are
# The number of ancestors behind an elite pool is set in two stages and must be the same in both,
# because the manuscript reports one contrast across Experiments 2, 3 and the validation run.
def _ancestors(path: Path, pattern: str) -> int:
    m = re.search(pattern, path.read_text(encoding="utf-8"))
    if not m:
        raise SystemExit(f"the number of ancestors is not in {path.name}")
    return int(m.group(1))


_anc = {_ancestors(SCR / "02_hybrids.R", r"\nnAncestors <- (\d+)L"),
        _ancestors(SCR / "12_technow.R", r"cfg\$nAncestors <- (\d+)L")}
if len(_anc) != 1:
    raise SystemExit(f"the two stages use different numbers of ancestors: {sorted(_anc)}")
put("e6_ancestors", _anc.pop())

rel = RES / "15_relatedness.json"
if rel.exists():
    E15 = json.loads(rel.read_text(encoding="utf-8"))
    for r in E15["founder_sources"]:
        tag = r["founders"]
        put(f"e3_rel_{tag}", r["relatedness"]["mean"], ci(r["relatedness"]))
        put(f"e3_rel_{tag}_mean", r["relatedness"]["mean"], f3(r["relatedness"]["mean"]))
        put(f"e3_me_pool_{tag}", r["me_pool"], f"{r['me_pool']:.1f}")
    put("e3_rel_reps", E15["founder_sources"][0]["replicates"],
        str(E15["founder_sources"][0]["replicates"]))
    # the manuscript quotes one cell of that grid, the one Experiment 3 reports in the text:
    # a quarter of parents never grown, low supply, the additive marker model
    for r in E15["classes"]:
        if (r["founders"] != "elite" or r["untested_frac"] != 0.25 or r["trait"] != 2
                or r["model"] != "A"):
            continue
        put(f"e3_elite_low_a_{r['class']}", r["acc_bv"]["mean"], ci(r["acc_bv"]))
        put(f"e3_elite_low_a_{r['class']}_mean", r["acc_bv"]["mean"], f3(r["acc_bv"]["mean"]))
    for r in E15["differences"]:
        if r["untested_frac"] != 0.25 or r["trait"] != 2 or r["model"] != "A":
            continue
        put(f"e3_rel_diff_{r['class']}", r["difference"]["mean"], ci(r["difference"]))
        put(f"e3_rel_diff_{r['class']}_mean", r["difference"]["mean"], f3(r["difference"]["mean"]))

# ------------------------------------------------ validation against a published programme
tech = RES / "13_technow.json"
if tech.exists():
    E6 = json.loads(tech.read_text(encoding="utf-8"))
    put("e6_reps", E6["replicates"], str(E6["replicates"]))
    put("e6_seconds", E6["seconds_per_replicate"], f"{E6['seconds_per_replicate']:.0f}")
    PB = E6["published"]
    put("e6_pub_crosses", int(PB["crosses"]), f"{int(PB['crosses']):,}".replace(",", "\u00a0"))
    put("e6_pub_dent", int(PB["dent_lines"]))
    put("e6_pub_flint", int(PB["flint_lines"]))
    put("e6_pub_train_dent", int(PB["dent_parents_in_training"]))
    put("e6_pub_train_flint", int(PB["flint_parents_in_training"]))
    put("e6_pub_h2", PB["heritability_entry_mean"], f2(PB["heritability_entry_mean"]))
    put("e6_pub_sca", E6["published_sca_share"], f3(E6["published_sca_share"]))
    for c in E6["calibration"]:
        tag = c["founders"]
        put(f"e6_{tag}_rel", c["relatedness_within_pool"]["mean"],
            f3(c["relatedness_within_pool"]["mean"]))
        put(f"e6_{tag}_sca", c["sca_share"]["mean"], f3(c["sca_share"]["mean"]))
        put(f"e6_{tag}_dd", c["degree_of_dominance_values"],
            " and ".join(f2(x) for x in c["degree_of_dominance_values"]))
    T6 = {(r["founders"], r["model"], r["class"], r["n_train"]): r for r in E6["rows"]}
    sizes = sorted({r["n_train"] for r in E6["rows"]})
    put("e6_train_lo", sizes[0], str(sizes[0]))
    put("e6_train_hi", sizes[-1], str(sizes[-1]))
    for nt in (sizes[0], sizes[-1]):
        for cls in ("T2", "T1", "T0"):
            r = T6[("coalescent", "additive", cls, nt)]
            put(f"e6_pub_{cls}_{nt}", r["accuracy_published"], f2(r["accuracy_published"]))
            for tag in ("coalescent", "elite"):
                q = T6[(tag, "additive", cls, nt)]
                put(f"e6_{tag}_{cls}_{nt}", q["accuracy_simulated"]["mean"],
                    ci(q["accuracy_simulated"]))
                put(f"e6_{tag}_{cls}_{nt}_mean", q["accuracy_simulated"]["mean"],
                    f3(q["accuracy_simulated"]["mean"]))
                put(f"e6_{tag}_{cls}_{nt}_diff", q["difference"], f3(q["difference"]))
                # the shortfall as a magnitude, for a sentence that already carries the direction
                put(f"e6_{tag}_{cls}_{nt}_gap", abs(q["difference"]), f3(abs(q["difference"])))

# ------------------------------------------------ Monte Carlo uncertainty of the estimates
# The precision of a simulated estimate is set by the number of replicates, and the reporting
# guidance for simulation studies asks for it beside the estimate. Where a cell is a mean over
# replicates the Monte Carlo standard error is sd / sqrt(n); where it is a rejection rate out of
# a fixed number of trials it is the binomial sqrt(p (1 - p) / trials). The largest value over
# the cells an experiment reports is what the design table prints.
import math  # noqa: E402


def mcse_mean(d) -> float | None:
    if not isinstance(d, dict) or d.get("sd") is None or not d.get("n"):
        return None
    return float(d["sd"]) / math.sqrt(float(d["n"]))


def mcse_rate(p: float, trials: int) -> float:
    return math.sqrt(max(p * (1.0 - p), 0.0) / float(trials))


put("e1_mcse_a", max(abs(r["se_ratio"]) for r in E1["part_a_shared_error"]["rows"]
                    if r.get("se_ratio") is not None), None)
N["e1_mcse_a"]["text"] = f"{N['e1_mcse_a']['value']:.3f}"
put("e1_mcse_b", max(abs(r["gain_over_late_image_se"]) for r in E1["part_b_flights"]["rows"]
                    if r.get("gain_over_late_image_se") is not None), None)
N["e1_mcse_b"]["text"] = f"{N['e1_mcse_b']['value']:.3f}"

# Experiments 2 and 3 run on two founder sources, so the precision the design table prints is the
# largest Monte Carlo standard error over the cells of both.
_e3 = [mcse_mean(r["acc_bv"]) for r in E3["accuracy_by_class"]]
if rel.exists():
    _e3 += [mcse_mean(r["acc_bv"]) for r in E15["classes"]]
put("e3_mcse", max(x for x in _e3 if x is not None), None)
N["e3_mcse"]["text"] = f"{N['e3_mcse']['value']:.3f}"
_dropped = [v["me_implied_replicates_dropped"] for var in E3["equation8"]["variants"]
            for v in var["rows"] if v.get("me_implied_replicates_dropped") is not None]
put("e3_me_dropped_max", max(_dropped), str(max(_dropped)))

put("e4_mcse", max(mcse_rate(r["rejection_rate"], P["trials"]) for r in E4["rows"]
                   if r.get("rejection_rate") is not None), None)
N["e4_mcse"]["text"] = f"{N['e4_mcse']['value']:.3f}"
put("e4_mcse_block", max(mcse_rate(b[k], b["trials"]) for b in E4["parent_block_test"]
                         for k in ("rejection_williams", "rejection_two_way_jackknife",
                                   "rejection_one_way_jackknife") if b.get(k) is not None), None)
N["e4_mcse_block"]["text"] = f"{N['e4_mcse_block']['value']:.3f}"
put("e4_mcse_size", mcse_rate(P["alpha"], P["trials"]), None)
N["e4_mcse_size"]["text"] = f"{N['e4_mcse_size']['value']:.4f}"

if gain.exists():
    put("e5_mcse", max(r["ratio_mcse"] for r in E5["per_cycle"]), None)
    N["e5_mcse"]["text"] = f"{N['e5_mcse']['value']:.3f}"
    put("e5_cum_mcse", E5["cumulative"]["ratio_mcse"], f"{E5['cumulative']['ratio_mcse']:.3f}")

if tech.exists():
    put("e6_mcse", max(x for x in (mcse_mean(r["accuracy_simulated"]) for r in E6["rows"])
                       if x is not None), None)
    N["e6_mcse"]["text"] = f"{N['e6_mcse']['value']:.3f}"

# ------------------------------------------------ values transcribed from published studies
pub = pd.read_csv(ROOT / "data" / "published_comparisons.csv")
for _, r in pub.iterrows():
    v = int(r["value"]) if r["fmt"] == "int" else float(r["value"])
    put(f"pub_{r['source']}_{r['item']}", v,
        f"{v:,}".replace(",", "\u00a0") if r["fmt"] == "int" else f2(v))

core.write(RES / "numbers.json", N)
print(f"wrote numbers.json: {len(N)} keys"
      f"{'' if gain.exists() else ' (experiment 5 not yet pooled)'}")
