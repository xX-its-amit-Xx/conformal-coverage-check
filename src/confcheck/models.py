"""The predictor, plus its own guess at how unsure it is."""
from __future__ import annotations

import numpy as np
from sklearn.ensemble import RandomForestRegressor


def make_forest(seed: int) -> RandomForestRegressor:
    """300 decision trees on substructure fingerprints plus four whole-molecule numbers."""
    return RandomForestRegressor(n_estimators=300, min_samples_leaf=1, n_jobs=2, random_state=seed)


def tree_spread(forest: RandomForestRegressor, X) -> np.ndarray:
    """Disagreement among the trees, used as a per-molecule difficulty estimate.

    Each tree gives its own prediction; the standard deviation across trees is large
    where the trees have seen little that resembles this molecule. A floor keeps the
    normalised intervals from collapsing to zero width.
    """
    per_tree = np.stack([t.predict(X) for t in forest.estimators_])
    return np.std(per_tree, axis=0) + 0.05
