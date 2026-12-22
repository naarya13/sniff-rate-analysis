# Sniff-rate analysis

Detects individual sniffs in a nasal respiration signal and measures how an
odour stimulus changes the sniffing rate in awake mice. The code is written in
both **MATLAB** and **Python**, and the two versions follow the same steps.

![example output](docs/example_odor_A.png)

## What it does

1. **Signal conditioning.** The signal is smoothed with a Savitzky-Golay
   filter (order 3, 21 samples) and then with a zero-phase Butterworth
   low-pass at 30 Hz. The filter runs forward and backward, so the sniff
   peaks do not shift in time.
2. **Sniff detection.** A sniff is a local maximum that rises above an
   adaptive threshold, `mean + 0.3·SD`. The threshold is computed separately
   for each 10-s segment, so it follows slow drifts in signal amplitude.
   Two sniffs must be at least 65 ms apart.
3. **Trial quality control.** A trial is rejected if it has a pause longer
   than 3 s, either between two sniffs or between a trial edge and the
   nearest sniff. Such a pause usually means signal loss or apnoea.
4. **Rates.**
   - Sniff rate is measured in a baseline window, −5 to 0 s from odour onset.
   - It is measured again in a response window, +2 to +7 s.
   - A smoothed rate time course is also computed: a 0.5-s centred boxcar,
     with the window shortened at the trial edges instead of zero-padded.
5. **Statistics.**
   - Each mouse's valid trials are averaged, so the mouse is the unit of
     replication, not the trial.
   - Baseline and response rates are compared with a paired, two-sided
     Wilcoxon signed-rank test for each stimulus.
   - p-values are Holm-corrected across stimuli.
   - The effect size is reported as the median log2(response/baseline).

All windows and thresholds are parameters (`Params` in Python,
`sniffrate.default_params` in MATLAB).

## How to run

**Python** (3.10+; numpy, scipy, pandas, matplotlib):

```
cd python
pip install -e ".[test]"
python demo.py        # writes data/synthetic_sniff.mat and results/*.png, *.csv
pytest                # checks against the synthetic ground truth
```

**MATLAB** (R2021a or later; Signal Processing Toolbox; Statistics and
Machine Learning Toolbox):

```
cd matlab
demo_sniff            % same analysis, writes results/matlab_*.png, *.csv
test_sniffrate        % ground-truth checks
```

Both languages read and write the same `.mat` layout, documented in
`python/sniffrate/io.py` and `matlab/+sniffrate/load_dataset.m`. A data set
made by one can be analysed by the other.

## Synthetic data

No experimental data are included. The demo generates synthetic data:

- 8 mice, 3 stimuli (`odor_A`, `odor_B`, `blank`), 6 trials each.
- Each trial is 30 s at 1 kHz, with the stimulus at 15 s.
- Breathing is a sinusoid-like signal whose instantaneous frequency is set
  directly, so the time of every inhalation peak is known exactly.
- Each mouse has its own resting rate, between 2.5 and 4 Hz.
- 0.3 s after onset, an odour multiplies the frequency by a gain (2.0, 1.5,
  or 1.0 for blank), which then decays back with a 5-s time constant.
- Each mouse has one trial with a 4-s signal dropout. Quality control must
  reject that trial.
- Noise is added: white noise, slow baseline drift, and cycle-to-cycle
  amplitude jitter.

The tests check four things against this ground truth:

- **Detection.** More than 98% of true sniffs are found within 40 ms, with
  fewer than 2% extra detections.
- **Quality control.** Exactly the dropout trials are rejected.
- **Rates.** Each trial's rates match the true rates.
- **Effect sizes.** The recovered log2 ratios match the value computed
  analytically from the generator. Both odours come out significant and the
  blank does not.

## Origin of this code

I wrote the original analyses during my postdoc at the University of Haifa
(Shusterman Lab, 2013-2015). This is a cleaned-up 2026 rewrite, tested on synthetic data.
The method is the same. The code is new, and it fixes
several problems in the original scripts. Among them:

- The low-pass cut-off had been normalised by the sampling rate instead of
  the Nyquist frequency.
- Segment boundaries were off by one sample, so segments overlapped and the
  end of each trace was never searched for sniffs.
- Trials were compared with an unpaired test.

No laboratory data are included, and no third-party code is used apart from
the standard libraries listed above.

> **Status:** the Python version has been run and passes its tests. The
> MATLAB version mirrors it function by function but **has not been run yet**;
> run `test_sniffrate` before relying on it.
