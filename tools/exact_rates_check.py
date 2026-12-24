"""PQCF's exact detector rates against Stim's sampling (reproduce/noise.md, "Exact rates instead of a sample").

site/data/exact-detector-rates.json holds the firing probability of every detector of
site/data/surface_d5_p006.dem, the expected detection events per shot and the per-round sums, computed by PQCF
(pq_qec) in exact rationals from the model's decimals. Nothing in them was sampled, so this compares them with
Stim's sampling of the same circuit: each detector's standardised difference, the total, and the rates per round.

    python tools/exact_rates_check.py OUT_DIR
"""
import json
import sys
from pathlib import Path

import numpy as np
import stim

out = Path(sys.argv[1])
SHOTS = 400000
d, p = 5, 0.006
ex = json.load(open("site/data/exact-detector-rates.json"))
rates = np.array(ex["detector_rates"])

c = stim.Circuit.generated("surface_code:rotated_memory_z", distance=d, rounds=d,
                           after_clifford_depolarization=p, before_round_data_depolarization=p,
                           before_measure_flip_probability=p, after_reset_flip_probability=p)
coords = c.get_detector_coordinates()
t = np.array([coords[i][2] for i in range(c.num_detectors)])
sample = c.compile_detector_sampler(seed=3).sample(SHOTS)
s = sample.mean(0)
z = (s - rates) / np.sqrt(rates * (1 - rates) / SHOTS)
sd_total = float(np.sqrt((rates * (1 - rates)).sum() / SHOTS))

res = {"what": ("PQCF's exact detector statistics of surface_d5_p006.dem against %d Stim shots of the same circuit: "
                "the largest standardised difference over the detectors, the total, and the rates per round" % SHOTS),
       "stim": stim.__version__, "shots": SHOTS, "detectors": int(c.num_detectors),
       "per_detector": {"max_abs_z": round(float(np.abs(z).max()), 3), "mean_z": round(float(z.mean()), 3),
                        "expected_max_of_n_normals": 2.9},
       "total_detection_events": {"exact": ex["total_detection_events"], "sampled": round(float(s.sum()), 6),
                                  "sampled_sd": round(sd_total, 6),
                                  "difference_in_sd": round(float((s.sum() - ex["total_detection_events"]) / sd_total), 2)},
       "rate_by_round": [{"round": int(r), "detectors": int((t == r).sum()),
                          "exact": round(ex["round_sums"][str(int(r))] / int((t == r).sum()), 6),
                          "sampled": round(float(sample[:, t == r].mean()), 6)} for r in sorted(set(t))]}
json.dump(res, open(out / "exact-rates-check.json", "w"), indent=1)
print(json.dumps(res["per_detector"]), json.dumps(res["total_detection_events"]))
