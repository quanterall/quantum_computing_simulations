"""The error models behind "Which knob moved", calibrated on the model and not on samples (reproduce/noise.md,
"Which knob moved, from exact profiles").

The published section raises each circuit-noise parameter until the total detection-event rate is 20 % higher,
bisecting on 5,000-shot samples. Here the bisection runs on the model's own expected total, sum over detectors of
(1 - prod(1 - 2 p_e))/2 over the mechanisms that flip each, which involves no sampling: Stim writes the detector error
model at each trial factor and the total follows from it. The bisection stops when the factor is known to 1e-9; the
root is numerical, the function it is the root of is not sampled. At each calibrated factor the model is written
out as Stim's flattened text, for PQCF to compute its per-round profile exactly.

    python tools/profile_models.py OUT_DIR
"""
import json
import sys
from pathlib import Path

import numpy as np
import stim

out = Path(sys.argv[1])
KNOBS = ["after_clifford_depolarization", "before_round_data_depolarization",
         "before_measure_flip_probability", "after_reset_flip_probability"]
TARGET = 1.20


def circuit(d, p, knob=None, f=1.0):
    kw = {k: p for k in KNOBS}
    if knob:
        kw[knob] = p * f
    return stim.Circuit.generated("surface_code:rotated_memory_z", distance=d, rounds=d, **kw)


def expected_total(c):
    """the model's expected detection events per shot, from its detector error model"""
    dem = c.detector_error_model(decompose_errors=False, flatten_loops=True)
    logs = np.zeros(c.num_detectors)
    for inst in dem.flattened():
        if inst.type == "error":
            factor = np.log1p(-2 * inst.args_copy()[0])
            for t in inst.targets_copy():
                if t.is_relative_detector_id():
                    logs[t.val] += factor
    return float(((1 - np.exp(logs)) / 2).sum())


def write(c, name):
    dem = c.detector_error_model(decompose_errors=False, flatten_loops=True)
    (out / name).write_text(f"# {name}: written by tools/profile_models.py, Stim {stim.__version__}\n" + str(dem) + "\n")


factors = {}
for d in (5, 7, 9):
    for p in (0.003, 0.006):
        base = expected_total(circuit(d, p))
        row = {"nominal_total": base}
        for knob in KNOBS:
            lo, hi = 1.0, 40.0
            while hi - lo > 1e-9:
                mid = (lo + hi) / 2
                lo, hi = (mid, hi) if expected_total(circuit(d, p, knob, mid)) < TARGET * base else (lo, mid)
            f = (lo + hi) / 2
            row[knob] = round(f, 9)
            write(circuit(d, p, knob, f), f"profile_d{d}_p{str(p)[2:]}_{knob}.dem")
        factors[f"d{d}_p{p}"] = row
        print(json.dumps({f"d{d}_p{p}": {k: v for k, v in row.items() if k != "nominal_total"}}), flush=True)

json.dump({"what": ("the factor each circuit-noise parameter needs for the model's expected total detection events "
                    "to rise by 20 %, found by bisection on the model's expected total (no sampling) to 1e-9"),
           "stim": stim.__version__, "target": TARGET, "factors": factors},
          open(out / "profile-factors.json", "w"), indent=1)
