"""Run the sniffing analysis end to end on synthetic data.

Usage (from this folder):  python demo.py
Writes ../data/synthetic_sniff.mat and figures/tables to ../results/.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # draw to files, no window needed
import matplotlib.pyplot as plt  # noqa: E402

from sniffrate import analyse, load_dataset, make_synthetic_dataset, save_dataset  # noqa: E402
from sniffrate.plotting import plot_stimulus  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent


def main() -> None:
    data_file = ROOT / "data" / "synthetic_sniff.mat"
    out = ROOT / "results"
    out.mkdir(exist_ok=True)

    # 1. make synthetic data and write it to disk, 2. read it back with the loader
    save_dataset(make_synthetic_dataset(seed=0), data_file)
    ds = load_dataset(data_file)
    print(f"{len(ds.trials)} trials, {ds.n_samples / ds.fs:.0f} s each at {ds.fs:.0f} Hz")

    res = analyse(ds)
    n_bad = int((~res.trials["valid"]).sum())
    print(f"rejected {n_bad} trial(s) by quality control")
    print("\nper-stimulus statistics (unit = mouse):")
    print(res.stats.round(4).to_string(index=False))

    res.trials.to_csv(out / "python_trials.csv", index=False)
    res.stats.to_csv(out / "python_stats.csv", index=False)
    for stim in sorted(ds.trials["stimulus"].unique()):
        fig = plot_stimulus(ds, res, stim)
        fig.savefig(out / f"python_{stim}.png", dpi=120)
        plt.close(fig)
    print(f"\nresults written to {out}")


if __name__ == "__main__":
    main()
