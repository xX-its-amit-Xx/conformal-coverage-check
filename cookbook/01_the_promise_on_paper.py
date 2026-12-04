"""Question: where does the promise "90% of the time" actually come from?

No chemistry and no model here - just the arithmetic. Scores are drawn from one
distribution for calibration and for test, which is exactly the assumption the
proof needs (exchangeability: any ordering of the pooled points is equally likely).
Under that assumption the interval keeps its promise, and this script shows it doing so.

Run:  python cookbook/01_the_promise_on_paper.py
Expected output:
    calibration points : 200
    cutoff q           : 1.514
    coverage, one draw : 0.905
    coverage, 500 draws: 0.901  (promised >= 0.900)
    with only 5 calibration points, q = inf  (ceil(6 * 0.9) = 6 > 5)
"""
import numpy as np

from confcheck import conformal

rng = np.random.default_rng(0)
alpha = 0.1

cal = np.abs(rng.standard_normal(200))
q = conformal.conformal_quantile(cal, alpha)
test = np.abs(rng.standard_normal(200))
print(f"calibration points : {len(cal)}")
print(f"cutoff q           : {q:.3f}")
print(f"coverage, one draw : {np.mean(test <= q):.3f}")

many = []
for _ in range(500):
    c = np.abs(rng.standard_normal(200))
    t = np.abs(rng.standard_normal(200))
    many.append(np.mean(t <= conformal.conformal_quantile(c, alpha)))
print(f"coverage, 500 draws: {np.mean(many):.3f}  (promised >= {1 - alpha:.3f})")

tiny = conformal.conformal_quantile(np.abs(rng.standard_normal(5)), alpha)
print(f"with only 5 calibration points, q = {tiny}  (ceil(6 * 0.9) = 6 > 5)")
