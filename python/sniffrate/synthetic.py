"""Synthetic respiration data with known sniff times.

Each trial is a sinusoid-like breathing trace whose instantaneous frequency is
set by hand, so the true time of every inhalation peak is known exactly. An
odour stimulus at ``onset_s`` raises the breathing frequency by a known gain
that decays back to baseline; a 'blank' stimulus has gain 1 (no change).
A few trials get a 4-second signal dropout and must be rejected by quality
control.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from .io import SniffDataset

DEFAULT_GAINS: dict[str, float] = {"odor_A": 2.0, "odor_B": 1.5, "blank": 1.0}


def make_synthetic_dataset(
    seed: int = 0,
    n_mice: int = 8,
    n_trials: int = 6,
    gains: dict[str, float] | None = None,
    fs: float = 1000.0,
    duration_s: float = 30.0,
    onset_s: float = 15.0,
    latency_s: float = 0.3,
    decay_s: float = 5.0,
    noise_sd: float = 0.15,
) -> SniffDataset:
    """Generate a data set of ``n_mice x len(gains) x n_trials`` trials.

    Ground truth stored in ``dataset.truth``:

    * ``sniff_idx`` - 0-based sample index of every true inhalation peak
    * ``valid`` - False for trials that contain a dropout
    * ``baseline_hz`` - the baseline breathing frequency of each trial
    """
    gains = DEFAULT_GAINS if gains is None else gains
    rng = np.random.default_rng(seed)
    n = int(round(duration_s * fs))
    t = np.arange(n) / fs

    signals, mice, stims, truth_idx, valid, base = [], [], [], [], [], []
    for m in range(n_mice):
        f0_mouse = rng.uniform(2.5, 4.0)  # resting sniff frequency, Hz
        # one trial per mouse gets a dropout (bad contact / apnoea)
        bad = (rng.integers(len(gains)), rng.integers(n_trials))
        for s_i, (stim, gain) in enumerate(gains.items()):
            for k in range(n_trials):
                f0 = f0_mouse * rng.uniform(0.95, 1.05)
                # stimulus-driven frequency profile: jump at onset+latency,
                # exponential return to baseline
                after = t >= onset_s + latency_s
                h = np.where(after, np.exp(-(t - onset_s - latency_s) / decay_s), 0.0)
                f = f0 * (1.0 + (gain - 1.0) * h)
                phase = 2 * np.pi * np.cumsum(f) / fs + rng.uniform(0, 2 * np.pi)
                # cycle-by-cycle amplitude jitter, interpolated smoothly
                n_cyc = int(phase[-1] / (2 * np.pi)) + 2
                amp_c = rng.normal(1.0, 0.12, n_cyc)
                amp = np.interp(phase / (2 * np.pi), np.arange(n_cyc), amp_c)
                clean = amp * np.sin(phase)
                drift = 0.15 * np.sin(2 * np.pi * rng.uniform(0.02, 0.06) * t + rng.uniform(0, 2 * np.pi))
                x = clean + drift + rng.normal(0, noise_sd, n)

                # true peaks of sin(phase): where phase crosses pi/2 + 2*pi*j
                wrapped = np.floor((phase - np.pi / 2) / (2 * np.pi))
                idx = np.flatnonzero(np.diff(wrapped) > 0) + 1

                is_valid = (s_i, k) != bad
                if not is_valid:
                    a, b = int(5 * fs), int(9 * fs)  # 4-s dropout
                    x[a:b] = drift[a:b] + rng.normal(0, 0.02, b - a)
                    idx = idx[(idx < a) | (idx >= b)]

                signals.append(x)
                mice.append(f"mouse{m + 1:02d}")
                stims.append(stim)
                truth_idx.append(idx.astype(np.int64))
                valid.append(is_valid)
                base.append(f0)

    return SniffDataset(
        fs=fs,
        onset_s=onset_s,
        signals=np.vstack(signals),
        trials=pd.DataFrame({"mouse": mice, "stimulus": stims}),
        truth={"sniff_idx": truth_idx, "valid": np.array(valid), "baseline_hz": np.array(base)},
    )
