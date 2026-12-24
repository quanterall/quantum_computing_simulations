"""Which parameter moved, from the per-round profile (reproduce/noise.md, "Which knob moved").

The total detection events say that a change is physical, not which knob it was. This asks what the shape of the
per-round profile adds. Rotated surface-code memories (rounds = d, all four circuit-noise parameters at p) sampled by
Stim; one parameter at a time is raised, each calibrated by bisection so that the total detection-event rate rises by
the same 20 %, so only the shape can tell them apart. The profile is the per-round firing rate divided by its mean
over the rounds; a 20,000-shot reference gives the profile of the nominal circuit and of each raised parameter.
A deployment sample of 512 shots is assigned to the candidate whose profile, scaled to the sample's own level, has
the smallest chi-square. Everything is seeded.

    python tools/round_profile.py OUT_DIR
"""
import json
import sys
from pathlib import Path

import numpy as np
import stim

out = Path(sys.argv[1])
TRIALS, SHOTS, REF, CAL = 100, 512, 20000, 5000
KNOBS = ["after_clifford_depolarization", "before_round_data_depolarization",
         "before_measure_flip_probability", "after_reset_flip_probability"]
TARGET = 1.20


def circuit(d, p, knob=None, f=1.0):
    kw = {k: p for k in KNOBS}
    if knob:
        kw[knob] = p * f
    return stim.Circuit.generated("surface_code:rotated_memory_z", distance=d, rounds=d, **kw)


rows = []
for d in (5, 7, 9):
    for p in (0.003, 0.006):
        c0 = circuit(d, p)
        coords = c0.get_detector_coordinates()
        t = np.array([coords[i][2] for i in range(c0.num_detectors)])
        rounds = sorted(set(t))
        detectors_per_round = np.array([(t == r).sum() for r in rounds])
        ref = c0.compile_detector_sampler(seed=0).sample(REF)
        base = ref.mean()

        factors, profiles = {}, {}
        for knob in KNOBS:
            lo, hi = 1.0, 40.0
            for _ in range(18):
                mid = (lo + hi) / 2
                rate = circuit(d, p, knob, mid).compile_detector_sampler(seed=1).sample(CAL).mean()
                lo, hi = (mid, hi) if rate < TARGET * base else (lo, mid)
            f = round((lo + hi) / 2, 3)
            factors[knob] = f
            r = circuit(d, p, knob, f).compile_detector_sampler(seed=2).sample(REF)
            shape = np.array([r[:, t == x].mean() for x in rounds])
            profiles[knob] = shape / shape.mean()
        nominal_shape = np.array([ref[:, t == x].mean() for x in rounds])
        profiles["nominal"] = nominal_shape / nominal_shape.mean()

        def called(x):
            q = np.array([x[:, t == r].mean() for r in rounds])
            n = detectors_per_round * len(x)
            chi = {k: float((((q - v * q.mean()) ** 2) / (v * q.mean() * (1 - v * q.mean()) / n)).sum())
                   for k, v in profiles.items()}
            return min(chi, key=chi.get)

        shares = {}
        for knob, c in [(k, circuit(d, p, k, factors[k])) for k in KNOBS] + [("nominal", c0)]:
            calls = [called(c.compile_detector_sampler(seed=700 + i).sample(SHOTS)) for i in range(TRIALS)]
            shares[knob] = {k: calls.count(k) / TRIALS for k in profiles if calls.count(k)}

        rows.append({"d": d, "p": p, "nominal_detection_rate": round(float(base), 5),
                     "factor_for_plus_20_percent": factors,
                     "profiles": {k: [round(float(x), 3) for x in v] for k, v in profiles.items()},
                     "called": shares})
        print(json.dumps(rows[-1]))

res = {"what": ("which of the four circuit-noise parameters was raised, from the per-round profile of 512 deployment "
                "shots; each parameter calibrated to the same 20 % rise in the total detection-event rate; the share "
                "of 100 trials assigned to each candidate"),
       "stim": stim.__version__, "trials": TRIALS, "shots": SHOTS, "reference_shots": REF,
       "calibration_shots": CAL, "total_rate_target": TARGET, "rows": rows}
json.dump(res, open(out / "round-profile.json", "w"), indent=1)
