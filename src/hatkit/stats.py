"""
FileName: stats.py

Author: Christopher M. Rogers (https://github.com/RogersChrisM/)

Description:
    Statistics helpers shared by the enrichment and null-model steps: BH-FDR,
    permutation p-values and a random-number generator that requires a seed.

Script Requirements:
    numpy

Associated Package:
    HATKit

First version: 2026-11-10
Revised 2026-12-04: header and docstrings in the HATKit house style

Usage:
    from hatkit.stats import bh_fdr, empirical_p, rng
"""

from __future__ import annotations

import numpy as np


def bh_fdr(pvals) -> np.ndarray:
    """
    Benjamini-Hochberg adjusted p-values.

    Params:
        - pvals (array-like): raw p-values; NaNs pass through unchanged.

    Returns:
        - adjusted (np.ndarray): BH-adjusted p-values, same order as the input.
    """
    p = np.asarray(pvals, dtype=float)
    out = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    m = int(ok.sum())
    if m == 0:
        return out
    order = np.argsort(p[ok])
    ranked = p[ok][order] * m / np.arange(1, m + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    adj = np.empty(m)
    adj[order] = np.clip(ranked, 0, 1)
    out[ok] = adj
    return out


def empirical_p(observed: float, null, alternative: str = "greater") -> float:
    """
    Permutation p-value with the +1 correction, (#null >= obs + 1) / (n + 1).
    The convention used by slop_sweep_shuffle_v3 and the cryptic overlap null.

    Params:
        - observed (float): the observed statistic.
        - null (array-like): statistics from the permutations.
        - alternative (str): 'greater' or 'less'. Default 'greater'.

    Returns:
        - p (float): one-sided empirical p-value.
    """
    null = np.asarray(null, dtype=float)
    if alternative == "greater":
        k = int((null >= observed).sum())
    elif alternative == "less":
        k = int((null <= observed).sum())
    else:
        raise ValueError("alternative must be 'greater' or 'less'")
    return (k + 1) / (null.size + 1)


def rng(seed: int | None) -> np.random.Generator:
    """
    Random-number generator for stochastic steps. A seed is required: v1.0's
    WT permutation test had none, so its p-values could not be reproduced.

    Params:
        - seed (int): random seed; None raises ValueError.

    Returns:
        - generator (np.random.Generator): seeded generator.
    """
    if seed is None:
        raise ValueError("pass an explicit seed; unseeded randomness is not allowed")
    return np.random.default_rng(seed)
