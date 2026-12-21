"""End-to-end analysis: smooth -> detect -> quality control -> rates -> stats."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from .detect import detect_sniffs, is_valid_trial
from .io import SniffDataset
from .preprocess import smooth_respiration
from .rate import window_rate
from .stats import compare_by_stimulus


@dataclass(frozen=True)
class Params:
    """Analysis parameters (times in seconds relative to stimulus onset)."""

    lowpass_hz: float = 30.0
    segment_s: float = 10.0
    k_std: float = 0.3
    min_interval_s: float = 0.065
    max_gap_s: float = 3.0
    pre_window: tuple[float, float] = (-5.0, 0.0)
    post_window: tuple[float, float] = (2.0, 7.0)


@dataclass
class Result:
    trials: pd.DataFrame  # one row per trial
    per_mouse: pd.DataFrame  # one row per mouse x stimulus (valid trials only)
    stats: pd.DataFrame  # one row per stimulus
    peaks: list[np.ndarray]  # detected sniffs per trial (0-based samples)
    smoothed: np.ndarray  # smoothed traces, n_trials x n_samples


def analyse(ds: SniffDataset, p: Params = Params()) -> Result:
    """Run the full analysis on a :class:`SniffDataset`."""
    y = smooth_respiration(ds.signals, ds.fs, lowpass_hz=p.lowpass_hz)
    peaks = [
        detect_sniffs(row, ds.fs, p.segment_s, p.k_std, p.min_interval_s) for row in y
    ]
    on = ds.onset_s
    trials = ds.trials.copy()
    # A list comprehension builds one value per trial (MATLAB: arrayfun / loop).
    trials["valid"] = [is_valid_trial(pk, ds.fs, ds.n_samples, p.max_gap_s) for pk in peaks]
    trials["pre_rate"] = [window_rate(pk, ds.fs, on + p.pre_window[0], on + p.pre_window[1]) for pk in peaks]
    trials["post_rate"] = [window_rate(pk, ds.fs, on + p.post_window[0], on + p.post_window[1]) for pk in peaks]

    # Average over each mouse's valid trials: the animal is the unit of replication.
    per_mouse = (
        trials[trials["valid"]]
        .groupby(["mouse", "stimulus"], as_index=False)[["pre_rate", "post_rate"]]
        .mean()
    )
    per_mouse["log2_ratio"] = np.log2(per_mouse["post_rate"] / per_mouse["pre_rate"])
    return Result(trials, per_mouse, compare_by_stimulus(per_mouse), peaks, y)
