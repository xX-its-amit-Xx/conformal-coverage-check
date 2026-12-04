"""The experiment: measure real coverage under three ways of choosing the test molecules.

For each seed:
  * Split the 1,128 molecules into train / calibration / test three ways:
      - "random"           : all three drawn at random (the textbook assumption holds)
      - "scaffold-test"    : test molecules' ring skeletons appear in neither train nor
                             calibration; calibration is drawn from the same pool as train
                             (the realistic case: you calibrate on what you have, then
                             predict new chemistry)
      - "scaffold-cal"     : the same scaffold-disjoint test set, but the calibration set
                             is itself scaffold-disjoint from train (the fix: calibrate on
                             data that is as unfamiliar as the test data will be)
  * Fit the forest on train, calibrate on calibration, and measure on test:
      - coverage  : share of true values inside the interval (promised >= 1 - alpha)
      - width     : mean interval width, in log10 solubility units
    for the plain interval and for the tree-spread-normalised interval.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from . import conformal, features, models, splits


@dataclass
class Row:
    regime: str
    variant: str
    seed: int
    coverage: float
    width: float
    n_test: int
    n_cal: int


@dataclass
class Prepared:
    smiles: list
    y: np.ndarray
    X: np.ndarray
    groups: np.ndarray
    cache: dict = field(default_factory=dict)


def prepare(df) -> Prepared:
    smiles = list(df["smiles"])
    X = np.hstack([features.fingerprint_matrix(smiles).astype(float),
                   features.descriptor_matrix(smiles)])
    groups = np.array([features.scaffold(s) for s in smiles])
    return Prepared(smiles=smiles, y=df["measured"].to_numpy(float), X=X, groups=groups)


def _three_way_random(n: int, seed: int, test_frac: float, cal_frac: float):
    rng = np.random.default_rng(seed)
    order = rng.permutation(n)
    n_test = int(round(n * test_frac))
    n_cal = int(round(n * cal_frac))
    test = order[:n_test]
    cal = order[n_test:n_test + n_cal]
    train = order[n_test + n_cal:]
    return np.sort(train), np.sort(cal), np.sort(test)


def _three_way_scaffold_test(groups, seed: int, test_frac: float, cal_frac: float):
    """Scaffold-disjoint test set; calibration drawn at random from what is left."""
    rest, test = splits.scaffold_split(groups, test_frac, seed)
    rng = np.random.default_rng(seed + 10_000)
    order = rng.permutation(len(rest))
    n_cal = int(round(len(groups) * cal_frac))
    cal = rest[np.sort(order[:n_cal])]
    train = rest[np.sort(order[n_cal:])]
    return train, cal, test


def _three_way_scaffold_cal(groups, seed: int, test_frac: float, cal_frac: float):
    """Scaffold-disjoint test set AND a scaffold-disjoint calibration set."""
    rest, test = splits.scaffold_split(groups, test_frac, seed)
    sub = groups[rest]
    inner_frac = min(0.9, (len(groups) * cal_frac) / max(len(rest), 1))
    sub_train, sub_cal = splits.scaffold_split(sub, inner_frac, seed + 20_000)
    return rest[sub_train], rest[sub_cal], test


def one_seed(prep: Prepared, seed: int, alpha: float, test_frac: float, cal_frac: float):
    regimes = {
        "random": _three_way_random(len(prep.y), seed, test_frac, cal_frac),
        "scaffold-test": _three_way_scaffold_test(prep.groups, seed, test_frac, cal_frac),
        "scaffold-cal": _three_way_scaffold_cal(prep.groups, seed, test_frac, cal_frac),
    }
    rows = []
    for regime, (train, cal, test) in regimes.items():
        forest = models.make_forest(seed).fit(prep.X[train], prep.y[train])
        p_cal = forest.predict(prep.X[cal])
        p_test = forest.predict(prep.X[test])
        res_cal = np.abs(prep.y[cal] - p_cal)

        q = conformal.conformal_quantile(res_cal, alpha)
        lo, hi = conformal.intervals(p_test, q)
        rows.append(Row(regime, "plain", seed,
                        conformal.coverage(prep.y[test], lo, hi),
                        conformal.mean_width(lo, hi), len(test), len(cal)))

        s_cal = models.tree_spread(forest, prep.X[cal])
        s_test = models.tree_spread(forest, prep.X[test])
        qn = conformal.conformal_quantile(res_cal / s_cal, alpha)
        lo, hi = conformal.intervals(p_test, qn, scale=s_test)
        rows.append(Row(regime, "normalised", seed,
                        conformal.coverage(prep.y[test], lo, hi),
                        conformal.mean_width(lo, hi), len(test), len(cal)))
    return rows


def run(df, seeds=range(10), alpha: float = 0.1, test_frac: float = 0.2, cal_frac: float = 0.2):
    prep = prepare(df)
    rows = []
    for seed in seeds:
        rows.extend(one_seed(prep, seed, alpha, test_frac, cal_frac))
    return rows


def summarise(rows, alpha: float):
    """Mean and standard deviation of coverage and width, per regime and variant."""
    out = {}
    for regime in ["random", "scaffold-test", "scaffold-cal"]:
        for variant in ["plain", "normalised"]:
            sel = [r for r in rows if r.regime == regime and r.variant == variant]
            if not sel:
                continue
            cov = np.array([r.coverage for r in sel])
            wid = np.array([r.width for r in sel])
            out[f"{regime}/{variant}"] = {
                "seeds": len(sel),
                "target_coverage": 1 - alpha,
                "coverage_mean": float(cov.mean()),
                "coverage_sd": float(cov.std()),
                "coverage_min": float(cov.min()),
                "coverage_max": float(cov.max()),
                "seeds_below_target": int((cov < 1 - alpha).sum()),
                "width_mean": float(wid.mean()),
                "width_sd": float(wid.std()),
                "n_test_mean": float(np.mean([r.n_test for r in sel])),
                "n_cal_mean": float(np.mean([r.n_cal for r in sel])),
            }
    return out
