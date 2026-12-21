"""One summary figure for a stimulus: example trace, raster, rate, before/after."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np

from .io import SniffDataset
from .pipeline import Params, Result
from .rate import mean_sem, rate_time_course


def plot_stimulus(ds: SniffDataset, res: Result, stimulus: str, p: Params = Params()) -> plt.Figure:
    """Summary figure for one stimulus (valid trials only)."""
    sel = np.flatnonzero((res.trials["stimulus"] == stimulus) & res.trials["valid"])
    t = np.arange(ds.n_samples) / ds.fs - ds.onset_s  # time from stimulus onset
    fig, ax = plt.subplots(4, 1, figsize=(8, 9), sharex=False, constrained_layout=True)

    i0 = sel[0]
    ax[0].plot(t, res.smoothed[i0], lw=0.6, color="0.3")
    ax[0].plot(t[res.peaks[i0]], res.smoothed[i0][res.peaks[i0]], "o", ms=3, color="tab:red")
    ax[0].set(title=f"{stimulus}: example trial with detected sniffs", ylabel="signal (a.u.)")

    for row, i in enumerate(sel):
        ax[1].vlines(t[res.peaks[i]], row + 0.6, row + 1.4, lw=0.6, color="k")
    ax[1].set(ylabel="trial", ylim=(0.5, len(sel) + 0.5))

    rate = rate_time_course([res.peaks[i] for i in sel], ds.fs, ds.n_samples)
    m, se = mean_sem(rate, axis=0)
    ax[2].fill_between(t, m - se, m + se, color="tab:blue", alpha=0.3, lw=0)
    ax[2].plot(t, m, color="tab:blue")
    ax[2].axvspan(*p.pre_window, color="0.85", zorder=0)
    ax[2].axvspan(*p.post_window, color="0.85", zorder=0)
    ax[2].set(ylabel="sniff rate (Hz)", xlabel="time from stimulus onset (s)")
    for a in ax[:3]:
        a.axvline(0, color="k", ls="--", lw=0.8)
        a.set_xlim(t[0], t[-1])

    pm = res.per_mouse[res.per_mouse["stimulus"] == stimulus]
    for _, r in pm.iterrows():
        ax[3].plot([0, 1], [r["pre_rate"], r["post_rate"]], "-o", color="0.5", ms=4)
    st = res.stats.set_index("stimulus").loc[stimulus]
    ax[3].set(
        xticks=[0, 1],
        xticklabels=[f"pre {p.pre_window} s", f"post {p.post_window} s"],
        xlim=(-0.5, 1.5),
        ylabel="sniff rate (Hz)",
        title=f"per mouse (n={int(st['n'])}), signed-rank p={st['p']:.3g}, Holm p={st['p_holm']:.3g}",
    )
    return fig
