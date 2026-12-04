"""Two ways to divide molecules into a training set and a test set."""
from __future__ import annotations

import numpy as np


def random_split(n: int, test_fraction: float, seed: int):
    """Shuffle all molecules and cut. Close relatives land on both sides."""
    rng = np.random.default_rng(seed)
    order = rng.permutation(n)
    n_test = int(round(n * test_fraction))
    return np.sort(order[n_test:]), np.sort(order[:n_test])


def scaffold_split(groups, test_fraction: float, seed: int):
    """Shuffle whole scaffold groups and cut. No scaffold is on both sides.

    Groups are added to the test set in shuffled order until it holds at least
    the requested share of molecules, so the test size can overshoot slightly.
    A group bigger than the whole test budget is always kept in training.
    """
    groups = np.asarray(groups)
    n = len(groups)
    budget = int(round(n * test_fraction))
    uniq, inverse, counts = np.unique(groups, return_inverse=True, return_counts=True)
    rng = np.random.default_rng(seed)
    test_groups, filled = [], 0
    for g in rng.permutation(len(uniq)):
        if counts[g] > budget:
            continue
        if filled >= budget:
            break
        test_groups.append(g)
        filled += counts[g]
    is_test = np.isin(inverse, test_groups)
    return np.flatnonzero(~is_test), np.flatnonzero(is_test)
