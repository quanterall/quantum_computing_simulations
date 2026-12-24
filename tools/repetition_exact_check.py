"""PQCF's exact repetition-code values against the published sweep (reproduce/sweeps.md, "Exact values").

site/data/repetition-exact.json holds, for each distance, the logical failure probability as a polynomial in p and
its exact value at every rate of the sweep, computed by PQCF (pq_qec:repetition_failure/1, expanded and evaluated in
exact rationals). This checks three things:

- the exact values against the two float columns of site/data/repetition-sweep.csv. The agreement is limited by the
  CSV's own p column, which is printed to six significant digits while the sweep computed its floats at the full
  precision of the rate: that rounding, not the arithmetic, sets the difference;
- the polynomial against the binomial tail recomputed here in Python's fractions, as an independent reading;
- the Monte Carlo column of the sweep against the exact value, in standard errors.

    python tools/repetition_exact_check.py OUT_DIR
"""
import csv
import json
import sys
from fractions import Fraction
from math import comb, sqrt
from pathlib import Path

out = Path(sys.argv[1])
ex = {d["distance"]: d for d in json.load(open("site/data/repetition-exact.json"))["distances"]}
rows = list(csv.DictReader(open("site/data/repetition-sweep.csv")))


def tail(d, p):
    return sum(comb(d, k) * p ** k * (1 - p) ** (d - k) for k in range(d // 2 + 1, d + 1))


worst_abs, worst_rel, worst_at, worst_python, mc = 0.0, 0.0, None, Fraction(0), []
for r in rows:
    d, p = int(r["distance"]), r["p"]
    e = Fraction(ex[d]["exact"][p]["fraction"])
    worst_python = max(worst_python, abs(e - tail(d, Fraction(p))))
    for col in ("logical_exact", "logical_closed_form"):
        diff = abs(float(r[col]) - float(e))
        if diff / max(float(e), 1e-300) > worst_rel:
            worst_rel, worst_abs, worst_at = diff / max(float(e), 1e-300), diff, {"distance": d, "p": p, "column": col}
    n, k = int(r["mc_shots"]), int(r["mc_failures"])
    se = sqrt(max(float(e) * (1 - float(e)) / n, 1e-300))
    mc.append((k / n - float(e)) / se)

res = {"what": ("PQCF's exact repetition-code failure probabilities against the published sweep: the two float "
                "columns, an independent recomputation of the binomial tail in exact fractions, and the sweep's "
                "Monte Carlo column in standard errors"),
       "rows": len(rows), "distances": sorted(ex),
       "polynomials": {str(d): ex[d]["polynomial"] for d in sorted(ex)},
       "exact_equals_python_fractions": worst_python == 0,
       "largest_relative_difference_from_csv": float("%.3g" % worst_rel),
       "largest_absolute_difference_from_csv": float("%.3g" % worst_abs),
       "largest_difference_at": worst_at,
       "note": ("the CSV prints p to six significant digits and its floats were computed at the full rate, so the "
                "difference is that rounding, not the arithmetic"),
       "monte_carlo_z": {"max_abs": round(max(abs(z) for z in mc), 2),
                         "mean": round(sum(mc) / len(mc), 3),
                         "rows_beyond_3_sd": sum(1 for z in mc if abs(z) > 3)}}
json.dump(res, open(out / "repetition-exact-check.json", "w"), indent=1)
print(json.dumps({k: v for k, v in res.items() if k != "polynomials"}))
