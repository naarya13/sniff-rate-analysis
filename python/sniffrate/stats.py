"""Paired statistics for before/after stimulus comparisons."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from numpy.typing import NDArray
from scipy import stats


@dataclass(frozen=True)
class PairedResult:
    """Result of a paired before/after comparison."""

    n: int
    median_before: float
    median_after: float
    median_log2_ratio: float
    statistic: float
    p: float


def paired_signrank(before: NDArray[np.floating], after: NDArray[np.floating]) -> PairedResult:
    """Wilcoxon signed-rank test on paired samples (two-sided).

    The same animal contributes a 'before' and an 'after' value, so the test
    must be paired; an unpaired test (two-sample t-test or rank-sum) ignores
    the pairing and loses power. With small n the exact null distribution is
    used (scipy: n <= 50 without ties; MATLAB's ``signrank``: n <= 15), so the
    two versions give identical p-values for up to 15 animals.
    """
    before = np.asarray(before, dtype=float)
    after = np.asarray(after, dtype=float)
    if before.shape != after.shape:
        raise ValueError("before and after must have the same shape")
    keep = ~(np.isnan(before) | np.isnan(after))
    before, after = before[keep], after[keep]
    res = stats.wilcoxon(after, before, alternative="two-sided", method="auto")
    return PairedResult(
        n=int(before.size),
        median_before=float(np.median(before)),
        median_after=float(np.median(after)),
        median_log2_ratio=float(np.median(np.log2(after / before))),
        statistic=float(res.statistic),
        p=float(res.pvalue),
    )


def holm(p: NDArray[np.floating]) -> NDArray[np.float64]:
    """Holm-Bonferroni adjusted p-values (controls the family-wise error)."""
    p = np.asarray(p, dtype=float)
    order = np.argsort(p)
    m = p.size
    adj = np.empty(m)
    running = 0.0
    for rank, idx in enumerate(order):
        running = max(running, (m - rank) * p[idx])  # enforce monotonicity
        adj[idx] = min(1.0, running)
    return adj


def compare_by_stimulus(per_mouse: pd.DataFrame) -> pd.DataFrame:
    """Before/after test for every stimulus, with Holm correction.

    Parameters
    ----------
    per_mouse
        One row per (mouse, stimulus) with columns ``mouse``, ``stimulus``,
        ``pre_rate`` and ``post_rate`` (already averaged over that mouse's
        trials, so the unit of replication is the animal, not the trial).
    """
    rows = []
    # groupby is the pandas way of looping over unique values (MATLAB: unique + loop)
    for stim, g in per_mouse.groupby("stimulus", sort=True):
        r = paired_signrank(g["pre_rate"].to_numpy(), g["post_rate"].to_numpy())
        rows.append({"stimulus": stim, **r.__dict__})
    out = pd.DataFrame(rows)
    out["p_holm"] = holm(out["p"].to_numpy())
    return out
