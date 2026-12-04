# conformal-coverage-check

**A prediction interval that promises "the true value is inside, 90% of the time" keeps that promise on
molecules like the ones it was calibrated on. Does it keep it on chemistry it has never seen?**

Short answer, on a public solubility table of 1,128 molecules: **no — coverage falls from 91% to 79%, on
every one of 10 seeds.** Calibrating on molecules that are themselves unfamiliar restores the promise (91%),
but the intervals get **50% wider** (2.18 → 3.28 log units). The promise was never free; on new chemistry you
pay for it in width, and if you do not pay you do not have it.

Everything runs on a laptop in about three minutes.

## The result

![Real coverage of a 90% interval under three regimes](results/coverage.png)

| Test molecules are… | Interval | Promised | Real coverage (mean ± sd, 10 seeds) | Worst seed | Seeds below promise | Mean width |
|---|---|---|---|---|---|---|
| Random (the assumption holds) | plain | 90% | **0.912** ± 0.013 | 0.894 | 3 of 10 | 2.35 |
| Random | normalised | 90% | 0.912 ± 0.017 | 0.876 | 2 of 10 | 2.28 |
| New chemistry, calibrated on familiar molecules | plain | 90% | **0.792** ± 0.048 | 0.726 | **10 of 10** | 2.18 |
| New chemistry, calibrated on familiar molecules | normalised | 90% | 0.842 ± 0.035 | 0.779 | 9 of 10 | 2.61 |
| New chemistry, calibrated on unfamiliar molecules | plain | 90% | **0.910** ± 0.035 | 0.858 | 5 of 10 | **3.28** |
| New chemistry, calibrated on unfamiliar molecules | normalised | 90% | 0.911 ± 0.052 | 0.805 | 4 of 10 | 3.57 |

Widths are in log10 of moles per litre: one unit is a factor of ten in solubility, so a width of 2.18 means
"somewhere in a 150-fold range" and 3.28 means "somewhere in a 1,900-fold range". Full numbers, including
every seed, are in [`results/RESULTS.md`](results/RESULTS.md) and
[`results/results.json`](results/results.json).

Four things to take from it:

1. **The failure is systematic, not noisy.** 10 of 10 seeds miss the promise in the realistic regime
   (a 79% interval sold as a 90% one). A method that failed by luck would miss on about half the seeds.
2. **The fix is to calibrate on data as unfamiliar as the test data**, which is a sentence about study
   design, not about algorithms. Mean coverage returns to 0.910.
3. **The fix is not free, and it is not perfect.** Intervals widen by half, and the spread across seeds
   triples (sd 0.013 → 0.035), so a single run can still land at 0.858. A "90%" interval you only measured
   once tells you little.
4. **Per-molecule difficulty scaling helps only partly.** Scaling each interval by how much the forest's
   trees disagree lifts coverage from 0.792 to 0.842 — real, but still short of 90%, and 20% wider. It
   reallocates width toward hard molecules; it does not create the information that is missing.

## What a conformal interval is, and why it can break

Every abbreviation and term used here is spelled out, because the mechanism is the point.

A model gives one number ("this molecule's solubility is −3.1"). A **prediction interval** gives a range plus
a promise about how often the truth lands in it. **Split conformal prediction** is the simplest way to build
one, and it is four lines of arithmetic:

1. Fit the model on a **training set**.
2. Run it on a separate **calibration set** and record each absolute miss, `|truth − prediction|`. These are
   the **scores**.
3. Take the k-th smallest score, with `k = ceil((n + 1) × (1 − alpha))`; call it **q**. With `alpha = 0.1`
   (a 90% promise) and 200 calibration molecules, `k = 181`, so q is the 181st smallest of 200 misses.
4. For a new molecule, the interval is `prediction ± q`.

**Why that works at all.** Nothing above assumes the model is good, or that the errors are bell-shaped. The
argument is a counting argument: pool the calibration scores and the new molecule's score, and ask where the
new one ranks. If all of them are **exchangeable** — any ordering of the pooled values is equally likely —
then the new score is equally likely to land in any of the `n + 1` rank positions, so the chance it exceeds
the 181st of 201 is at most 20/201 ≈ 10%. The promise rides entirely on that exchangeability, and the exact
coverage it buys is `k / (n + 1)` = 181/201 = 90.05%. A bad model gets wide intervals, not wrong ones.

**Why it breaks here.** Exchangeability is a statement about where the data came from, and a scaffold split
deliberately breaks it. A **scaffold** (Bemis–Murcko scaffold) is what is left of a molecule when the side
groups are stripped off: its ring systems and the chains joining them. Chemistry datasets come in families
that share a scaffold. If the test molecules' scaffolds appear nowhere in training or calibration, then the
model's misses on test molecules are drawn from a *different, wider* distribution than its misses on
calibration molecules. The counting argument no longer applies, and q — computed from the easy misses — is
too small. Coverage falls to 79%.

**The same principle, elsewhere.** This is not a chemistry fact. Any interval, score threshold, or p-value
calibrated on one population and applied to another inherits the same hole: a diagnostic calibrated at one
hospital and deployed at another, a spam filter's threshold set on last year's mail, a forecast interval
fitted before a regime change. Wherever you hear "calibrated", the question to ask is *calibrated on what,
and does the new case come from the same place?*

## The three regimes, precisely

| Name | Training set | Calibration set | Test set |
|---|---|---|---|
| `random` | random 60% | random 20% | random 20% — relatives everywhere |
| `scaffold-test` | random share of the rest | random share of the rest | scaffold-disjoint 20%: **the realistic case.** You calibrate on the molecules you happen to have, then predict new chemistry. |
| `scaffold-cal` | scaffold-disjoint from calibration | scaffold-disjoint from training | the same scaffold-disjoint 20% — **the fix** |

In `scaffold-cal`, calibration molecules are as unfamiliar to the model as the test molecules will be, so the
misses used to set q are drawn from the right distribution again.

## Run it

```bash
git clone https://github.com/xX-its-amit-Xx/conformal-coverage-check
cd conformal-coverage-check
pip install -e ".[test]"

confcheck fetch      # downloads the public table and checks its SHA-256 fingerprint
confcheck run        # 10 seeds, writes results/ (about 3 minutes)
pytest               # 14 tests
```

Then the cookbook, each file one question with its expected output in the docstring:

```bash
python cookbook/01_the_promise_on_paper.py        # where "90% of the time" comes from (no chemistry)
python cookbook/02_one_molecules_interval.py      # the interval for one real molecule
python cookbook/03_where_the_promise_breaks.py    # one seed of the real experiment
```

## Data

A public table of 1,128 molecules with measured water solubility (the ESOL / Delaney table, as distributed
by the MoleculeNet benchmark). It is **downloaded at run time and not redistributed here**, because its
download address states no licence. Source address, retrieval date, byte count, SHA-256 fingerprint and
known defects (11 molecules listed twice, 6 of those with conflicting measurements) are in
[`DATA.md`](DATA.md).

## What this does not show

- **It does not show that conformal prediction is broken.** It shows that its assumption can be broken, by
  the ordinary practice of testing on new chemistry. The guarantee is conditional and this measures the
  condition.
- **One dataset, one model, one score function.** 1,128 molecules, a random forest, absolute residuals. A
  different dataset, a neural network, or a quantile-regression score could shift every number here. The
  direction of the effect should survive; the size of it is not a constant of nature.
- **"Unfamiliar" is operationalised as one specific thing**: no shared Bemis–Murcko scaffold. Molecules can
  share a scaffold and behave differently, or differ in scaffold and behave alike. A different definition of
  unfamiliar would give a different gap.
- **Coverage is measured marginally**, averaged over the whole test set. An interval can hit 90% overall and
  still be badly wrong for one chemical family — that is **conditional** coverage, which split conformal
  does not promise and this repository does not measure.
- **The restored 0.910 is a mean over 10 seeds, not a guarantee per run.** Its worst seed is 0.858.
- **No causal claim about the width increase.** Wider intervals in `scaffold-cal` are consistent with the
  task genuinely being harder on unseen scaffolds, not only with better calibration.

One methodological note worth repeating, because it bit this repository during development: the first
version of the synthetic-data test asserted mean coverage ≥ 0.900 exactly, and it failed at 0.8985. The
guarantee was fine; the estimate of it was noisy (400 repeats, standard error ≈ 0.001). The test now compares
against the exact `k / (n + 1)` with a three-standard-error allowance, and
[`tests/test_conformal.py`](tests/test_conformal.py) says so in its docstring. Any one-off "coverage looks
about right" check is open to the same mistake in the other direction.

## Licence and authorship

Code: GPL-3.0-or-later ([`LICENSE`](LICENSE)). The data is not redistributed; see `DATA.md`.

Built with AI assistance; reviewed, run and maintained by Amit Shenoy.

## Sibling project

[`solubility-split-check`](https://github.com/xX-its-amit-Xx/solubility-split-check) asks the prior
question on the same table: how much of a model's *accuracy* survives a scaffold split (a random forest's
error rises 27%). This repository asks what happens to its *stated uncertainty*. Accuracy degrades
gracefully; the coverage promise does not — it is either kept or it is not.
