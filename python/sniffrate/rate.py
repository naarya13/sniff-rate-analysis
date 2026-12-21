"""Sniff-rate estimates: per-window rates and a smoothed rate time course."""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
from numpy.typing import NDArray


def window_rate(
    peaks: NDArray[np.integer], fs: float, t_start: float, t_stop: float
) -> float:
    """Sniff rate (Hz) in the half-open window [t_start, t_stop) seconds.

    Times are relative to the first sample of the trial (sample 0 = 0 s).
    """
    if t_stop <= t_start:
        raise ValueError("t_stop must be after t_start")
    t = np.asarray(peaks) / fs
    n = np.count_nonzero((t >= t_start) & (t < t_stop))
    return n / (t_stop - t_start)


def rate_time_course(
    peaks_per_trial: Sequence[NDArray[np.integer]],
    fs: float,
    n_samples: int,
    smooth_s: float = 0.5,
) -> NDArray[np.float64]:
    """Smoothed instantaneous sniff rate for each trial.

    Each trial is turned into a 0/1 event train (1 at every sniff), which is
    averaged in a sliding boxcar of ``smooth_s`` seconds and expressed in Hz.
    Near the trial edges the window is shortened to the samples that exist
    (rather than padding with zeros), so the rate is not biased downwards at
    the start and end of a trial.

    Returns
    -------
    numpy.ndarray
        Array of shape (n_trials, n_samples), rate in Hz.
    """
    # Odd window length keeps the window centred on each sample.
    w = 2 * int(round(smooth_s * fs / 2)) + 1
    kernel = np.ones(w)
    # How many real samples fall inside the window at each position.
    support = np.convolve(np.ones(n_samples), kernel, mode="same")
    out = np.zeros((len(peaks_per_trial), n_samples))
    for i, pk in enumerate(peaks_per_trial):
        train = np.zeros(n_samples)
        train[np.asarray(pk, dtype=int)] = 1.0
        counts = np.convolve(train, kernel, mode="same")
        # events per sample -> events per second
        out[i] = counts / support * fs
    return out


def mean_sem(x: NDArray[np.floating], axis: int = 0) -> tuple[NDArray, NDArray]:
    """Mean and standard error of the mean along ``axis`` (NaNs ignored).

    SEM = SD / sqrt(n) with the sample SD (``ddof=1``, as MATLAB's ``std``).
    """
    x = np.asarray(x, dtype=float)
    n = np.sum(~np.isnan(x), axis=axis)
    m = np.nanmean(x, axis=axis)
    # numpy's std defaults to ddof=0 (population SD); MATLAB's std uses N-1.
    sd = np.nanstd(x, axis=axis, ddof=1)
    return m, sd / np.sqrt(n)
