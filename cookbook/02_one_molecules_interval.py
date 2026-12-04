"""Question: what does a prediction interval for one real molecule look like?

Fits the forest on 700 molecules, calibrates on 200, and prints the interval for a
single held-out molecule under the plain and the tree-spread-normalised recipes.

Run:  python cookbook/02_one_molecules_interval.py
Expected output: shape as below (exact numbers depend on scikit-learn's version)
    molecule         : Prometryn
    true solubility  : -4.10
    prediction       : -3.34
    plain interval   : [-4.33, -2.34]  width 1.99   contains truth: True
    normalised       : [-4.44, -2.24]  width 2.20   contains truth: True
"""
import numpy as np

from confcheck import conformal, data, experiment, models

df = data.load()
prep = experiment.prepare(df)

rng = np.random.default_rng(0)
order = rng.permutation(len(df))
train, cal, test = order[:700], order[700:900], order[900:]

forest = models.make_forest(0).fit(prep.X[train], prep.y[train])
res_cal = np.abs(prep.y[cal] - forest.predict(prep.X[cal]))
spread_cal = models.tree_spread(forest, prep.X[cal])

i = test[0]
pred = float(forest.predict(prep.X[[i]])[0])
spread = float(models.tree_spread(forest, prep.X[[i]])[0])
truth = float(prep.y[i])

q = conformal.conformal_quantile(res_cal, 0.1)
qn = conformal.conformal_quantile(res_cal / spread_cal, 0.1)

print(f"molecule         : {df['name'][i]}")
print(f"true solubility  : {truth:.2f}")
print(f"prediction       : {pred:.2f}")
for label, half in (("plain interval  ", q), ("normalised      ", qn * spread)):
    lo, hi = pred - half, pred + half
    print(f"{label} : [{lo:.2f}, {hi:.2f}]  width {hi - lo:.2f}   "
          f"contains truth: {lo <= truth <= hi}")
