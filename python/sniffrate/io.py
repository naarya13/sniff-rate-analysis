"""Loading and saving of sniffing data sets (.mat files, readable by MATLAB too).

File layout (all variables at the top level of the .mat file):

``fs``          sampling rate, Hz (scalar)
``onset_s``     stimulus onset, seconds from trial start (scalar)
``signals``     respiration traces, n_trials x n_samples
``mouse``       cell array of strings, one per trial
``stimulus``    cell array of strings, one per trial

Synthetic files also carry ground truth (``true_sniff_idx``, a cell array of
sample indices, and ``true_valid``); real data would not. Indices are stored
1-based in the file (MATLAB convention) and converted to 0-based on loading.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd
from numpy.typing import NDArray
from scipy import io as sio


@dataclass
class SniffDataset:
    """Respiration traces plus per-trial metadata."""

    fs: float
    onset_s: float
    signals: NDArray[np.float64]  # (n_trials, n_samples)
    trials: pd.DataFrame  # columns: mouse, stimulus (one row per trial)
    truth: dict = field(default_factory=dict)  # optional ground truth

    @property
    def n_samples(self) -> int:
        return int(self.signals.shape[1])


def _cellstr(a: np.ndarray) -> list[str]:
    # loadmat returns a MATLAB cell array of strings as an object array of
    # 1-element string arrays; flatten that into a plain Python list.
    return [str(np.asarray(v).squeeze()) for v in np.asarray(a).ravel()]


def load_dataset(path: str | Path) -> SniffDataset:
    """Read a data set written by :func:`save_dataset` or the MATLAB generator."""
    m = sio.loadmat(path, squeeze_me=False)
    trials = pd.DataFrame({"mouse": _cellstr(m["mouse"]), "stimulus": _cellstr(m["stimulus"])})
    truth = {}
    if "true_sniff_idx" in m:
        # MATLAB counts from 1, Python from 0
        truth["sniff_idx"] = [np.asarray(v).ravel().astype(np.int64) - 1 for v in m["true_sniff_idx"].ravel()]
        truth["valid"] = np.asarray(m["true_valid"]).ravel().astype(bool)
    return SniffDataset(
        fs=float(m["fs"].squeeze()),
        onset_s=float(m["onset_s"].squeeze()),
        signals=np.asarray(m["signals"], dtype=float),
        trials=trials,
        truth=truth,
    )


def save_dataset(ds: SniffDataset, path: str | Path) -> None:
    """Write a data set to a .mat file (MATLAB v5 format, compressed)."""
    out = {
        "fs": ds.fs,
        "onset_s": ds.onset_s,
        "signals": ds.signals.astype(np.float32),
        # An object array of strings becomes a MATLAB cell array.
        "mouse": np.array(ds.trials["mouse"].tolist(), dtype=object),
        "stimulus": np.array(ds.trials["stimulus"].tolist(), dtype=object),
    }
    if ds.truth:
        cells = np.empty(len(ds.truth["sniff_idx"]), dtype=object)
        for i, v in enumerate(ds.truth["sniff_idx"]):
            cells[i] = np.asarray(v, dtype=np.float64) + 1  # 0-based -> 1-based
        out["true_sniff_idx"] = cells
        out["true_valid"] = np.asarray(ds.truth["valid"], dtype=np.uint8)
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    sio.savemat(path, out, do_compression=True)
