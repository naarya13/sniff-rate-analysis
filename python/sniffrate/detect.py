"""Sniff (inhalation peak) detection and trial quality control."""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray
from scipy import signal


def detect_sniffs(
    x: NDArray[np.floating],
    fs: float,
    segment_s: float = 10.0,
    k_std: float = 0.3,
    min_interval_s: float = 0.065,
) -> NDArray[np.int64]:
    """Detect sniff peaks with a threshold that adapts to slow changes.

    The trace is cut into consecutive, non-overlapping segments of
    ``segment_s`` seconds (the last segment takes whatever is left). Within
    each segment a peak counts as a sniff if it is higher than
    ``mean + k_std * std`` of that segment and at least ``min_interval_s``
    away from a higher neighbouring peak.

    Parameters
    ----------
    x
        Smoothed 1-D respiration trace (see :func:`smooth_respiration`).
    fs
        Sampling rate in Hz.
    segment_s
        Length of the segments over which the threshold is computed.
    k_std
        Threshold above the segment mean, in units of the segment SD.
    min_interval_s
        Minimum time between two sniffs (refractory period).

    Returns
    -------
    numpy.ndarray
        Sorted sample indices (0-based) of detected sniffs.
    """
    x = np.asarray(x, dtype=float)
    if x.ndim != 1:
        raise ValueError("detect_sniffs expects a 1-D trace")
    seg = int(round(segment_s * fs))
    distance = max(1, int(round(min_interval_s * fs)))
    # Piecewise-constant threshold: one value per segment, stored per sample.
    # range(start, stop, step) gives the segment starts 0, seg, 2*seg, ...
    # Python slices x[a:b] exclude b, so consecutive segments never overlap.
    threshold = np.empty_like(x)
    for start in range(0, x.size, seg):
        chunk = x[start : start + seg]
        threshold[start : start + seg] = chunk.mean() + k_std * chunk.std()
    # Peaks are searched on the whole trace (height may be an array in scipy),
    # so a sniff that sits on a segment boundary is not lost.
    idx, _ = signal.find_peaks(x, height=threshold, distance=distance)
    return idx.astype(np.int64)


def is_valid_trial(
    peaks: NDArray[np.integer],
    fs: float,
    n_samples: int,
    max_gap_s: float = 3.0,
    min_sniffs: int = 2,
) -> bool:
    """Reject trials with a breathing pause or signal loss.

    A trial is kept only if it has at least ``min_sniffs`` sniffs and no gap
    longer than ``max_gap_s`` between consecutive sniffs, nor between the
    trial edges and the first/last sniff.
    """
    if len(peaks) < min_sniffs:
        return False
    # Include the trial edges so a dead stretch at the start or end also counts.
    edges = np.concatenate(([0], np.asarray(peaks), [n_samples - 1]))
    return bool(np.all(np.diff(edges) <= max_gap_s * fs))
