"""What catches a reversed detector order on 512 shots (reproduce/noise.md, "Detector order on 512 shots").

Rotated surface-code memories (rounds = d, all four circuit-noise parameters at p) sampled by Stim. A deployment
sample of 512 shots, with its detector order reversed (detector i read as n - 1 - i), is compared with a nominal
reference of 20,000 shots by four statistics that use detector data only; each threshold is the 99th percentile of
the same statistic over 100 samples without the reversal (1 % false alarms). With logical outcomes, the decoded
failures of 512 shots (PyMatching, the nominal error model) are compared too. Everything is seeded.

    python tools/order_check.py OUT_DIR
"""
import json
import sys
from pathlib import Path

import numpy as np
import pymatching
import stim
from scipy.stats import binomtest

out = Path(sys.argv[1])
TRIALS, SHOTS, REF = 100, 512, 20000
NAMES = ["per_detector_max_z", "per_round_max_z", "first_minus_final_round", "mean_matching_weight"]


def circuit(d, p):
    return stim.Circuit.generated("surface_code:rotated_memory_z", distance=d, rounds=d,
                                  after_clifford_depolarization=p, before_round_data_depolarization=p,
                                  before_measure_flip_probability=p, after_reset_flip_probability=p)


rows = []
for d in (5, 7, 9):
    for p in (0.003, 0.006):
        c = circuit(d, p)
        n = c.num_detectors
        coords = c.get_detector_coordinates()
        t = np.array([coords[i][2] for i in range(n)])
        rounds = sorted(set(t))
        m = pymatching.Matching.from_detector_error_model(c.detector_error_model(decompose_errors=True))
        ref = c.compile_detector_sampler(seed=0).sample(REF)
        m0 = ref.mean(0)
        _, w0 = m.decode_batch(ref[:5000], return_weights=True)
        per_round_ref = [ref[:, t == r].sum(1) for r in rounds]

        def stats(x):
            k = len(x)
            q = x.mean(0)
            pp = np.clip((q * k + m0 * REF) / (k + REF), 1e-4, 0.9999)
            z = np.abs(q - m0) / np.sqrt(pp * (1 - pp) * (1 / k + 1 / REF))
            rz = np.array([(x[:, t == r].sum(1).mean() - s.mean()) / np.sqrt(s.var() / k)
                           for r, s in zip(rounds, per_round_ref)])
            _, w = m.decode_batch(x, return_weights=True)
            return [z.max(), np.abs(rz).max(), abs(rz[0] - rz[-1]), abs(w.mean() - w0.mean()) / (w0.std() / np.sqrt(k))]

        null, rev = [], []
        fail, fail_rev, caught = [], [], 0
        for trial in range(TRIALS):
            x, obs = c.compile_detector_sampler(seed=100 + trial).sample(SHOTS, separate_observables=True)
            null.append(stats(x))
            rev.append(stats(x[:, ::-1]))
            # with outcomes: decoded failures, an independent nominal sample against the reversed one
            y, oy = c.compile_detector_sampler(seed=1000 + trial).sample(SHOTS, separate_observables=True)
            k1 = int((m.decode_batch(y) != oy).any(1).sum())
            k2 = int((m.decode_batch(x[:, ::-1]) != obs).any(1).sum())
            fail.append(k1)
            fail_rev.append(k2)
            caught += binomtest(k2, k1 + k2, 0.5).pvalue < 0.01 if k1 + k2 else 0
        null, rev = np.array(null), np.array(rev)
        thr = np.quantile(null, 0.99, axis=0)
        same = c.compile_detector_sampler(seed=7).sample(SHOTS)
        firing = [round(float(same[:, t == r].sum(0).mean()), 1) for r in rounds]
        rows.append({"d": d, "p": p, "detectors": n,
                     "caught": {nm: float((rev[:, i] > thr[i]).mean()) for i, nm in enumerate(NAMES)},
                     "with_outcomes": {"decoded_failures_nominal_mean": float(np.mean(fail)),
                                       "decoded_failures_reversed_mean": float(np.mean(fail_rev)),
                                       "caught": caught / TRIALS},
                     "same_shots": {"detector_counts_changed": int((same.sum(0) != same[:, ::-1].sum(0)).sum()),
                                    "total_changed": bool(same.sum() != same[:, ::-1].sum()),
                                    "mean_firings_per_detector_by_round": firing}})
        print(json.dumps(rows[-1]))

res = {"what": ("a reversed detector order in 512 deployment shots against 20,000 nominal shots: the share of 100 "
                "trials in which each statistic exceeds its 1 % false-alarm threshold"),
       "stim": stim.__version__, "pymatching": pymatching.__version__, "trials": TRIALS, "shots": SHOTS,
       "reference_shots": REF, "rows": rows}
json.dump(res, open(out / "detector-order-check.json", "w"), indent=1)
