"""Split conformal prediction for regression, written out so every step is visible.

The recipe:
1. Fit a model on the training set.
2. On a separate calibration set, record how far off it is: score_i = |y_i - prediction_i|.
3. Take the ceil((n + 1) * (1 - alpha)) -th smallest score as q.
4. For a new molecule, the interval is prediction +/- q.

The promise: if calibration and test molecules are exchangeable (drawn the same way, so
any ordering of them is equally likely), the interval contains the truth with probability
at least 1 - alpha. Nothing about the model has to be right for this to hold; it is the
exchangeability that carries it. This package measures what happens when it does not hold.
"""
from __future__ import annotations

import math

import numpy as np


def conformal_quantile(scores, alpha: float) -> float:
    """The finite-sample-corrected quantile of calibration scores."""
    scores = np.sort(np.asarray(scores, dtype=float))
    n = len(scores)
    if n == 0:
        raise ValueError("need at least one calibration score")
    k = math.ceil((n + 1) * (1 - alpha))
    if k > n:
        return float("inf")  # too few calibration points for this alpha: infinite interval
    return float(scores[k - 1])


def intervals(pred, q: float, scale=None):
    """prediction +/- q (or +/- q * scale for the normalised variant)."""
    pred = np.asarray(pred, dtype=float)
    half = q if scale is None else q * np.asarray(scale, dtype=float)
    return pred - half, pred + half


def coverage(y, lo, hi) -> float:
    """Share of true values that fall inside their interval."""
    y = np.asarray(y, dtype=float)
    return float(np.mean((y >= lo) & (y <= hi)))


def mean_width(lo, hi) -> float:
    return float(np.mean(np.asarray(hi) - np.asarray(lo)))
