"""Check the analysis against the synthetic ground truth."""

from __future__ import annotations

import numpy as np
import pytest

from sniffrate import analyse, detect_sniffs, make_synthetic_dataset, smooth_respiration, window_rate
from sniffrate.io import load_dataset, save_dataset

# A detection within 40 ms of a true sniff counts as a hit. The top of a slow
# (3 Hz) breath is broad, so noise and baseline drift move the measured peak by
# 10-20 ms; 40 ms is still under a third of the shortest cycle in the data
# (8 Hz -> 125 ms), so one detection cannot match two different sniffs.
TOL_S = 0.040


@pytest.fixture(scope="module")
def ds():
    return make_synthetic_dataset(seed=1)


@pytest.fixture(scope="module")
def res(ds):
    return analyse(ds)


def _match(det: np.ndarray, true: np.ndarray, tol: int) -> tuple[int, np.ndarray]:
    """Number of true sniffs with a detection within tol, and timing errors."""
    if det.size == 0:
        return 0, np.array([])
    j = np.clip(np.searchsorted(det, true), 1, det.size - 1)
    nearest = np.where(np.abs(det[j - 1] - true) <= np.abs(det[j] - true), det[j - 1], det[j])
    err = nearest - true
    hit = np.abs(err) <= tol
    return int(hit.sum()), err[hit]


def test_detection_matches_truth(ds, res):
    tol = int(TOL_S * ds.fs)
    hits = n_true = n_det = 0
    errors = []
    for i in np.flatnonzero(ds.truth["valid"]):
        h, e = _match(res.peaks[i], ds.truth["sniff_idx"][i], tol)
        hits += h
        n_true += ds.truth["sniff_idx"][i].size
        n_det += res.peaks[i].size
        errors.append(e)
    err = np.concatenate(errors)
    assert hits / n_true > 0.98  # sensitivity
    assert (n_det - hits) / n_det < 0.02  # false detections
    assert np.median(np.abs(err)) <= 5  # samples (= ms at 1 kHz)


def test_quality_control_flags_dropouts(ds, res):
    np.testing.assert_array_equal(res.trials["valid"].to_numpy(), ds.truth["valid"])


def test_window_rates_match_truth(ds, res):
    on = ds.onset_s
    for i in np.flatnonzero(ds.truth["valid"]):
        true_pre = window_rate(ds.truth["sniff_idx"][i], ds.fs, on - 5, on)
        true_post = window_rate(ds.truth["sniff_idx"][i], ds.fs, on + 2, on + 7)
        assert res.trials.loc[i, "pre_rate"] == pytest.approx(true_pre, abs=0.41)  # <= 2 sniffs in 5 s
        assert res.trials.loc[i, "post_rate"] == pytest.approx(true_post, abs=0.41)


def test_statistics_recover_effects(res):
    st = res.stats.set_index("stimulus")
    assert st.loc["odor_A", "p_holm"] < 0.05 and st.loc["odor_A", "median_log2_ratio"] > 0.3
    assert st.loc["odor_B", "p_holm"] < 0.05 and st.loc["odor_B", "median_log2_ratio"] > 0.1
    assert st.loc["blank", "p_holm"] > 0.05
    assert abs(st.loc["blank", "median_log2_ratio"]) < 0.1


def test_effect_size_matches_generator(res):
    """The generator multiplies the frequency by 1 + (gain-1)*exp(-(t-0.3)/5) after
    onset; its mean over the post window (+2..+7 s) gives the expected ratio."""
    t = np.linspace(2.0, 7.0, 5001)
    mean_h = np.exp(-(t - 0.3) / 5.0).mean()
    st = res.stats.set_index("stimulus")
    for stim, gain in {"odor_A": 2.0, "odor_B": 1.5, "blank": 1.0}.items():
        expected = np.log2(1 + (gain - 1) * mean_h)
        assert st.loc[stim, "median_log2_ratio"] == pytest.approx(expected, abs=0.05)


def test_lowpass_cutoff_is_in_hz():
    """A 30-Hz cut-off must pass 10 Hz and suppress 100 Hz (the old code used 15 Hz)."""
    fs = 1000.0
    t = np.arange(int(5 * fs)) / fs
    for f, lo, hi in [(10.0, 0.95, 1.05), (100.0, 0.0, 0.05)]:
        y = smooth_respiration(np.sin(2 * np.pi * f * t), fs, sg_window=3, sg_order=1)
        gain = y[1000:-1000].std() / np.sin(2 * np.pi * f * t)[1000:-1000].std()
        assert lo <= gain <= hi, (f, gain)


def test_peak_indices_have_no_offset():
    fs = 1000.0
    x = np.zeros(25_000)
    true = np.array([100, 9_999, 10_000 + 500, 24_000])
    for k in true:
        x[k - 20 : k + 21] = np.hanning(41)
    np.testing.assert_array_equal(detect_sniffs(x, fs, min_interval_s=0.05), true)


def test_mat_round_trip(tmp_path, ds):
    f = tmp_path / "d.mat"
    save_dataset(ds, f)
    back = load_dataset(f)
    assert back.trials.equals(ds.trials)
    np.testing.assert_allclose(back.signals, ds.signals, atol=1e-6)
    for a, b in zip(back.truth["sniff_idx"], ds.truth["sniff_idx"]):
        np.testing.assert_array_equal(a, b)
