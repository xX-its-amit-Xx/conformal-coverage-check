"""Unit tests for the conformal machinery, on numbers whose answer can be worked out by hand."""
from __future__ import annotations

import math

import numpy as np
import pytest

from confcheck import conformal


def test_quantile_is_the_kth_smallest_score():
    scores = [0.5, 0.1, 0.4, 0.2, 0.3]  # n = 5
    # k = ceil((5 + 1) * 0.9) = ceil(5.4) = 6 > 5 -> infinite interval
    assert conformal.conformal_quantile(scores, 0.1) == float("inf")
    # alpha = 0.2: k = ceil(6 * 0.8) = 5 -> the 5th smallest = 0.5
    assert conformal.conformal_quantile(scores, 0.2) == pytest.approx(0.5)
    # alpha = 0.5: k = ceil(3.0) = 3 -> the 3rd smallest = 0.3
    assert conformal.conformal_quantile(scores, 0.5) == pytest.approx(0.3)


def test_quantile_needs_enough_calibration_points():
    # With n calibration points, a (1 - alpha) interval is only finite when
    # ceil((n + 1)(1 - alpha)) <= n, i.e. n >= 1/alpha - 1.
    for n in range(1, 30):
        scores = np.arange(n, dtype=float)
        finite = math.isfinite(conformal.conformal_quantile(scores, 0.1))
        assert finite == (n >= 9)


def test_quantile_rejects_empty_input():
    with pytest.raises(ValueError):
        conformal.conformal_quantile([], 0.1)


def test_intervals_are_symmetric_and_scaled():
    lo, hi = conformal.intervals([0.0, 1.0], 0.5)
    assert lo.tolist() == [-0.5, 0.5]
    assert hi.tolist() == [0.5, 1.5]
    lo, hi = conformal.intervals([0.0, 0.0], 2.0, scale=[0.5, 2.0])
    assert lo.tolist() == [-1.0, -4.0]
    assert hi.tolist() == [1.0, 4.0]


def test_coverage_counts_the_endpoints_as_inside():
    y = [0.0, 1.0, 2.0]
    lo, hi = np.array([0.0, 0.5, 5.0]), np.array([0.5, 1.5, 6.0])
    assert conformal.coverage(y, lo, hi) == pytest.approx(2 / 3)


def test_mean_width():
    assert conformal.mean_width([0.0, 1.0], [2.0, 2.0]) == pytest.approx(1.5)


def test_coverage_guarantee_holds_on_exchangeable_synthetic_data():
    """The promise, checked on data that satisfies its assumption.

    No model here: scores are drawn from one distribution for calibration and for test,
    which is exactly the exchangeability the proof needs.

    The guarantee is about the average over draws of BOTH sets, and its exact value is
    k / (n_cal + 1) with k = ceil((n_cal + 1)(1 - alpha)) -- here 181 / 201 = 0.9005,
    just above the promised 0.900. A single estimate of that average from a finite number
    of repeats carries Monte Carlo error of about sd / sqrt(reps), so this test allows
    three standard errors rather than demanding >= 0.900 exactly. (Demanding it exactly
    is how this test first failed, at 0.8985: not a broken guarantee, a noisy estimate
    of it. The same trap catches any "coverage looks fine" check run once.)
    """
    rng = np.random.default_rng(0)
    alpha, n_cal, n_test, reps = 0.1, 200, 200, 400
    k = math.ceil((n_cal + 1) * (1 - alpha))
    expected = k / (n_cal + 1)
    assert expected >= 1 - alpha

    covered = []
    for _ in range(reps):
        cal = np.abs(rng.standard_normal(n_cal))
        test = np.abs(rng.standard_normal(n_test))
        q = conformal.conformal_quantile(cal, alpha)
        covered.append(float(np.mean(test <= q)))
    covered = np.array(covered)
    standard_error = covered.std(ddof=1) / math.sqrt(reps)
    assert covered.mean() == pytest.approx(expected, abs=3 * standard_error)
