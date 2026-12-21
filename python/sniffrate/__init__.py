"""Sniff detection and stimulus-locked sniff-rate analysis."""

from .detect import detect_sniffs, is_valid_trial
from .io import SniffDataset, load_dataset, save_dataset
from .pipeline import Params, Result, analyse
from .preprocess import smooth_respiration
from .rate import mean_sem, rate_time_course, window_rate
from .stats import compare_by_stimulus, holm, paired_signrank
from .synthetic import make_synthetic_dataset

__all__ = [
    "Params", "Result", "SniffDataset", "analyse", "compare_by_stimulus",
    "detect_sniffs", "holm", "is_valid_trial", "load_dataset",
    "make_synthetic_dataset", "mean_sem", "paired_signrank", "rate_time_course",
    "save_dataset", "smooth_respiration", "window_rate",
]
