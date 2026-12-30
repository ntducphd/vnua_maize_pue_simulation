"""Shared helpers for the R10 simulations.

Every function takes an explicit generator. No module-level randomness.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from scipy import stats

RESULTS = Path(__file__).resolve().parents[1] / "results"


def rng_for(seed: int) -> np.random.Generator:
    """One generator per stage, from an explicit seed."""
    return np.random.default_rng(seed)


def intensity(p: float) -> float:
    """Selection intensity of the normal distribution at proportion p."""
    x = stats.norm.ppf(1.0 - p)
    return float(stats.norm.pdf(x) / p)


def bivariate(n: int, r: float, rng: np.random.Generator) -> tuple[np.ndarray, np.ndarray]:
    """Two standard normal vectors with correlation r."""
    a = rng.standard_normal(n)
    b = rng.standard_normal(n)
    return a, r * a + math.sqrt(max(0.0, 1.0 - r * r)) * b


def select_mean(values: np.ndarray, on: np.ndarray, p: float) -> float:
    """Mean of values in the top proportion p of on."""
    k = max(1, int(round(p * on.size)))
    idx = np.argsort(on)[::-1][:k]
    return float(values[idx].mean())


def boot_ci(x: np.ndarray, reps: int, rng: np.random.Generator, level: float = 0.95) -> tuple[float, float]:
    """Percentile bootstrap interval of a mean."""
    n = x.size
    draws = np.empty(reps)
    for b in range(reps):
        draws[b] = x[rng.integers(0, n, n)].mean()
    lo, hi = np.quantile(draws, [(1 - level) / 2, 1 - (1 - level) / 2])
    return float(lo), float(hi)


def fisher_ci(r: float, n: int, level: float = 0.95) -> tuple[float, float]:
    """Confidence interval of a correlation through Fisher's z."""
    if n < 4:
        return (float("nan"), float("nan"))
    z = math.atanh(max(-0.999999, min(0.999999, r)))
    s = 1.0 / math.sqrt(n - 3)
    q = stats.norm.ppf(1 - (1 - level) / 2)
    return float(math.tanh(z - q * s)), float(math.tanh(z + q * s))


def write(name: str, payload: dict) -> Path:
    """Write a result file with sorted keys, so a rerun reproduces it byte for byte."""
    RESULTS.mkdir(parents=True, exist_ok=True)
    path = RESULTS / name
    text = json.dumps(payload, indent=2, sort_keys=True, ensure_ascii=False)
    path.write_text(text + "\n", encoding="utf-8", newline="\n")
    return path


def rounded(x: float, nd: int = 4) -> float:
    """Round for storage, so small floating-point drift does not change a file."""
    return float(np.round(float(x), nd))
