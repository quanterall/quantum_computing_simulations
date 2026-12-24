"""Which knob moved, from exact profiles (reproduce/noise.md, "Which knob moved, from exact profiles").

The published section (tools/round_profile.py) takes its five candidate profiles from 20,000-shot samples and
calibrates each raised parameter by bisection on 5,000-shot samples. Here both come from the model:
site/data/exact-profiles.json holds PQCF's exact profiles and the factors that lift the model's expected total by
exactly 20 %. The classification is the published one, unchanged - the chi-square of a 512-shot sample's per-round
rates against each candidate profile scaled to the sample's level, the smallest winning - so the comparison isolates
what the exact profiles and the exact calibration change.

    python tools/round_profile_exact.py OUT_DIR
"""
import json
import sys
from pathlib import Path

import numpy as np
import stim

out = Path(sys.argv[1])
TRIALS, SHOTS = 100, 512
KNOBS = ["after_clifford_depolarization", "before_round_data_depolarization",
         "before_measure_flip_probability", "after_reset_flip_probability"]
exact = json.load(open("site/data/exact-profiles.json"))["models"]
published = {(r["d"], r["p"]): r for r in json.load(open("site/data/round-profile.json"))["rows"]}


def circuit(d, p, knob=None, f=1.0):
    kw = {k: p for k in KNOBS}
    if knob:
        kw[knob] = p * f
    return stim.Circuit.generated("surface_code:rotated_memory_z", distance=d, rounds=d, **kw)


rows = []
for m in exact:
    d, p = m["distance"], m["p"]
    profiles = {k: np.array(v) for k, v in m["profiles"].items()}
    c0 = circuit(d, p)
    co = c0.get_detector_coordinates()
    t = np.array([co[i][2] for i in range(c0.num_detectors)])
    rounds = sorted(set(t))
    per_round = np.array([(t == r).sum() for r in rounds])

    def called(x):
        q = np.array([x[:, t == r].mean() for r in rounds])
        n = per_round * len(x)
        chi = {k: float((((q - v * q.mean()) ** 2) / (v * q.mean() * (1 - v * q.mean()) / n)).sum())
               for k, v in profiles.items()}
        return min(chi, key=chi.get)

    shares = {}
    for knob, c in [(k, circuit(d, p, k, m["factor_for_plus_20_percent"][k])) for k in KNOBS] + [("nominal", c0)]:
        calls = [called(c.compile_detector_sampler(seed=700 + i).sample(SHOTS)) for i in range(TRIALS)]
        shares[knob] = {"called_right": calls.count(knob) / TRIALS,
                        "published": published[(d, p)]["called"][knob].get(knob, 0.0),
                        "calls": {k: calls.count(k) / TRIALS for k in profiles if calls.count(k)}}
    pf = published[(d, p)]["factor_for_plus_20_percent"]
    rows.append({"d": d, "p": p,
                 "factor_exact": m["factor_for_plus_20_percent"],
                 "factor_published": pf,
                 "factor_relative_error_of_the_published": {k: round(pf[k] / m["factor_for_plus_20_percent"][k] - 1, 4)
                                                             for k in KNOBS},
                 "called": shares})
    print(json.dumps({"d": d, "p": p, "right": {k: (v["called_right"], v["published"]) for k, v in shares.items()}}),
          flush=True)

json.dump({"what": ("the published classification of a raised circuit-noise parameter from the per-round profile, run "
                    "with PQCF's exact profiles and the model-calibrated factors; the share of 100 trials called right, "
                    "beside the published share from sampled profiles and a sampled calibration"),
           "stim": stim.__version__, "trials": TRIALS, "shots": SHOTS, "rows": rows},
          open(out / "round-profile-exact.json", "w"), indent=1)
