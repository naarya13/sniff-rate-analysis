"""Respiration signal conditioning.

The raw signal is a nasal flow / pressure trace sampled at ``fs`` Hz. It is
cleaned in two steps:

1. Savitzky-Golay smoothing (polynomial order 3, 21-sample window), which
   removes sample-to-sample noise while keeping the shape of each sniff.
2. A zero-phase Butterworth low-pass filter. Zero phase (forward-backward
   filtering) matters here because sniff times are read from peak positions;
   a one-way filter would shift every peak by the filter's group delay.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import NDArray
from scipy import signal


def smooth_respiration(
    x: NDArray[np.floating],
    fs: float,
    sg_order: int = 3,
    sg_window: int = 21,
    lowpass_hz: float = 30.0,
    filter_order: int = 2,
) -> NDArray[np.float64]:
    """Smooth a respiration trace (or each row of a trials x samples array).

    Parameters
    ----------
    x
        1-D trace or 2-D array with one trial per row.
    fs
        Sampling rate in Hz.
    sg_order, sg_window
        Savitzky-Golay polynomial order and window length (samples, odd).
    lowpass_hz
        Low-pass cut-off in Hz. Must be below the Nyquist frequency fs/2.
    filter_order
        Butterworth order. ``filtfilt``-style filtering doubles the effective
        order and gives zero phase shift.

    Returns
    -------
    numpy.ndarray
        Smoothed signal, same shape as ``x``.
    """
    x = np.asarray(x, dtype=float)
    nyquist = fs / 2.0
    if not 0 < lowpass_hz < nyquist:
        raise ValueError(f"lowpass_hz must be in (0, {nyquist}) Hz, got {lowpass_hz}")

    # axis=-1 filters along time for every row at once; in MATLAB you would
    # loop over trials or rely on column-wise operation of filtfilt.
    y = signal.savgol_filter(x, window_length=sg_window, polyorder=sg_order, axis=-1)

    # Note the normalisation: scipy (like MATLAB's butter) expects the cut-off
    # as a fraction of the Nyquist frequency, i.e. lowpass_hz / (fs / 2).
    # Passing fs= lets scipy do that division for us.
    sos = signal.butter(filter_order, lowpass_hz, btype="low", fs=fs, output="sos")
    # Second-order sections ("sos") are numerically safer than [b, a].
    return signal.sosfiltfilt(sos, y, axis=-1)
