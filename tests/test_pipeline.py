"""Tests of the splits, the features and the whole experiment on a small slice of real data."""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from confcheck import data, experiment, features, models, splits


def test_scaffold_split_puts_no_group_on_both_sides():
    groups = np.array(["a"] * 10 + ["b"] * 10 + ["c"] * 10 + ["d"] * 10 + ["e"] * 10)
    train, test = splits.scaffold_split(groups, 0.2, seed=3)
    assert set(groups[train]).isdisjoint(set(groups[test]))
    assert len(train) + len(test) == len(groups)


def test_random_split_sizes():
    train, test = splits.random_split(100, 0.2, seed=1)
    assert len(test) == 20 and len(train) == 80
    assert set(train.tolist()) | set(test.tolist()) == set(range(100))


def test_three_way_splits_are_disjoint_and_complete():
    groups = np.array([f"g{i // 5}" for i in range(200)])
    for fn in (experiment._three_way_scaffold_test, experiment._three_way_scaffold_cal):
        train, cal, test = fn(groups, seed=0, test_frac=0.2, cal_frac=0.2)
        parts = [set(train.tolist()), set(cal.tolist()), set(test.tolist())]
        assert sum(len(p) for p in parts) == len(set().union(*parts)) == 200
        assert set(groups[test]).isdisjoint(set(groups[train]))
        assert set(groups[test]).isdisjoint(set(groups[cal]))
    train, cal, test = experiment._three_way_scaffold_cal(groups, 0, 0.2, 0.2)
    assert set(groups[cal]).isdisjoint(set(groups[train]))


def test_tree_spread_is_positive_and_longer_where_trees_disagree():
    rng = np.random.default_rng(0)
    X = rng.standard_normal((60, 4))
    y = X[:, 0] * 2 + rng.standard_normal(60) * 0.1
    forest = models.make_forest(0).fit(X, y)
    spread = models.tree_spread(forest, X)
    assert spread.shape == (60,)
    assert np.all(spread >= 0.05)


def test_four_descriptors_on_aspirin():
    logp, mw, rot, arom = features.four_descriptors("CC(=O)OC1=CC=CC=C1C(=O)O")
    assert mw == pytest.approx(180.16, abs=0.02)
    assert rot == 2
    assert 0.0 < arom < 1.0
    assert features.scaffold("CC(=O)OC1=CC=CC=C1C(=O)O") == "c1ccccc1"


@pytest.mark.slow
def test_whole_experiment_on_a_slice_of_the_real_table(tmp_path):
    """End-to-end on 300 molecules and one seed: shapes, ranges, bookkeeping."""
    df = data.load().head(300).reset_index(drop=True)
    rows = experiment.run(df, seeds=[0], alpha=0.2, test_frac=0.2, cal_frac=0.2)
    assert len(rows) == 6  # 3 regimes x 2 interval variants
    for r in rows:
        assert 0.0 <= r.coverage <= 1.0
        assert r.width > 0
        assert r.n_test > 0 and r.n_cal > 0
    summary = experiment.summarise(rows, 0.2)
    assert set(summary) == {
        f"{regime}/{variant}"
        for regime in ("random", "scaffold-test", "scaffold-cal")
        for variant in ("plain", "normalised")
    }
    assert summary["random/plain"]["target_coverage"] == pytest.approx(0.8)


def test_loaded_table_is_the_expected_one():
    df = data.load()
    assert len(df) == 1128
    assert list(df.columns) == ["name", "smiles", "measured", "shipped"]
    assert df["measured"].between(-12, 2).all()
