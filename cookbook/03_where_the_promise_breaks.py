"""Question: how much coverage is lost on new chemistry, and does calibrating on
unfamiliar molecules win it back?

One seed of the real experiment, printed as three lines. The headline run (10 seeds)
is `confcheck run`; this is the cheap version a reader can follow.

Run:  python cookbook/03_where_the_promise_breaks.py
Expected output: shape as below (see results/RESULTS.md for the 10-seed means)
    promised coverage: 90%
    random                                             plain 0.91  normalised 0.88
    new chemistry, calibrated on familiar molecules    plain 0.83  normalised 0.83
    new chemistry, calibrated on unfamiliar molecules  plain 0.91  normalised 0.91
"""
from confcheck import data, experiment

LABELS = {
    "random": "random                                           ",
    "scaffold-test": "new chemistry, calibrated on familiar molecules  ",
    "scaffold-cal": "new chemistry, calibrated on unfamiliar molecules",
}

df = data.load()
rows = experiment.run(df, seeds=[0], alpha=0.1)
print("promised coverage: 90%")
for regime, label in LABELS.items():
    by_variant = {r.variant: r for r in rows if r.regime == regime}
    print(f"{label}  plain {by_variant['plain'].coverage:.2f}  "
          f"normalised {by_variant['normalised'].coverage:.2f}")
