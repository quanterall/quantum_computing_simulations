"""Our stabilizer sampler against Stim with exact tests (quanterall.com, Results · gate-level noise).

For each detector at every one of the study's 21 points, and each pair of detectors (joint firing) at d = 5,
p = 0.6 %: the counts from our sample (k1) and from Stim's (k2), equal shot numbers. Under agreement k1 given
k1 + k2 is Binomial(k1 + k2, 1/2): a two-sided binomial test, valid for small counts. The tests are not
independent (detectors share errors), so the share of small p-values is a guide, not a calibrated test; the
smallest p-value is also given Bonferroni-corrected (times the number of tests).

The p-values are computed in exact integer arithmetic, the way PQCF's pq_mc does (decision record Q2): the smaller
tail of Binomial(n, 1/2) is a sum of binomial coefficients over 2^n, so a p-value is one rational and nothing is
rounded until it is printed. SciPy's binomtest is run beside it as a cross-check and the largest relative
difference is reported; it has always been within 1e-12, so this changes the method and not the conclusions.

    ~/quanterall/.venv-tools/bin/python tools/stim_exact.py BENCH_DIR site/data
"""
import json
import sys
from pathlib import Path

import numpy as np
import stim
from fractions import Fraction
from scipy.stats import binomtest

bench, out = Path(sys.argv[1]), Path(sys.argv[2])


def ours(name, c, shots):
    raw = np.fromfile(bench / f"{name}.bin", dtype=np.uint8).reshape(c.num_detectors + c.num_observables, -1)
    return np.unpackbits(raw, axis=1, bitorder="little")[:, :shots].T.astype(bool)[:, :c.num_detectors]


SCIPY_DRIFT = [0.0]                       # the largest relative difference seen against SciPy


def test_half(k, n):
    """the two-sided p-value of k of n against 1/2, exactly: twice the smaller tail, capped at 1"""
    if n == 0:
        return Fraction(1)
    m = min(k, n - k)
    c, tail = 1, 1
    for j in range(1, m + 1):
        c = c * (n - j + 1) // j        # C(n, j) from C(n, j - 1), in integers
        tail += c
    p = Fraction(2 * tail, 1 << n)
    return p if p < 1 else Fraction(1)


def exact(k1, k2):
    ps = []
    for a, b in zip(k1, k2):
        a, b = int(a), int(b)
        p = test_half(a, a + b)
        ps.append(p)
        if a + b > 0:                   # the cross-check: SciPy on the same test
            f = binomtest(a, a + b, 0.5).pvalue
            if f > 0:
                SCIPY_DRIFT[0] = max(SCIPY_DRIFT[0], abs(float(p) - f) / f)
    return ps


def ours_obs(name, c, shots):
    raw = np.fromfile(bench / f"{name}.bin", dtype=np.uint8).reshape(c.num_detectors + c.num_observables, -1)
    return np.unpackbits(raw, axis=1, bitorder="little")[:, :shots].T.astype(bool)[:, c.num_detectors:]


def summarise(ps):
    smallest = min(ps)
    below = sum(1 for p in ps if p < Fraction(27, 10000))
    return {"tests": len(ps), "share_p_below_0.0027": below / len(ps), "expected_share": 0.0027,
            "smallest_p": float(smallest), "smallest_p_bonferroni": float(min(Fraction(1), smallest * len(ps)))}


single, pairs, det_obs, logical = [], [], [], []
power = None
for run in json.load(open(bench / "study.json")):
    text = open(bench / f"{run['name']}.stim").read()
    c = stim.Circuit(text)
    a, ao = ours(run["name"], c, run["shots"]), ours_obs(run["name"], c, run["shots"])
    b, bo = c.compile_detector_sampler(seed=run["seed"]).sample(run["shots"], separate_observables=True)
    single.append(exact(a.sum(0), b.sum(0)))
    # each detector together with the logical observable: the correlation that sets the logical error rate
    det_obs.append(exact((a & ao).sum(0), (b & bo).sum(0)))
    if run["d"] == 5 and run["p"] == 0.006:
        iu = np.triu_indices(c.num_detectors, 1)
        joint = lambda d: sum(((d[k:k + 5000, :, None] & d[k:k + 5000, None, :])[:, iu[0], iu[1]]).sum(0) for k in range(0, len(d), 5000))
        pairs = exact(joint(a), joint(b))
        # power: the same tests between Stim at p = 0.6 % and Stim at p = 0.65 % must find the difference
        c2 = stim.Circuit(text.replace("(0.006)", "(0.0065)"))
        b2, _ = c2.compile_detector_sampler(seed=99).sample(run["shots"], separate_observables=True)
        power = summarise(exact(b2.sum(0), b.sum(0)))
single, det_obs = [p for ps in single for p in ps], [p for ps in det_obs for p in ps]

# the logical error rates themselves, decoded, from the study's table (tools/stab_study.py)
import csv  # noqa: E402
for row in csv.DictReader(open(out / "surface-circuit-noise.csv")):
    k1, k2 = int(row["beam_failures"]), int(row["stim_failures"])
    logical.append({"d": int(row["distance"]), "p": float(row["p"]), "beam_failures": k1, "stim_failures": k2,
                    "p_value": float(test_half(k1, k1 + k2))})

res = {"detectors": summarise(single), "detector_and_observable": summarise(det_obs), "pairs": summarise(pairs),
       "logical_error_rates": {"tests": len(logical), "smallest_p": min(r["p_value"] for r in logical),
                               "smallest_p_bonferroni": min(1.0, min(r["p_value"] for r in logical) * len(logical)),
                               "rows": logical},
       "power_check": {"what": "Stim at p = 0.65 % against Stim at p = 0.6 %, d = 5, per detector: the tests must find this", **power},
       "method": ("the p-values are exact: the smaller tail of Binomial(n, 1/2) as a sum of binomial coefficients "
                  "over 2^n, in integer arithmetic, as PQCF's pq_mc computes it"),
       "scipy_max_relative_difference": float("%.3g" % SCIPY_DRIFT[0]),
       "note": ("two-sided binomial tests of our count against Stim's, conditional on their sum; the tests are "
                "correlated (detectors share error mechanisms), so the shares are a guide rather than a calibrated test")}
json.dump(res, open(out / "stim-agreement.json", "w"), indent=1)
print(json.dumps({k: (v if k != "logical_error_rates" else {kk: vv for kk, vv in v.items() if kk != "rows"}) for k, v in res.items()}, indent=1))
