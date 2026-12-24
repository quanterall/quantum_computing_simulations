"""PQCF's exact detector rates against Stim's sampling (reproduce/noise.md, "Exact rates instead of a sample").

site/data/exact-detector-rates.json holds, for each of the six published memories, the firing probability of every
detector, the expected detection events per shot and the per-round sums, computed by PQCF (pq_qec) in exact
rationals from the decimals of the model. Nothing in them was sampled, so this compares them with Stim's sampling of
the same circuits: each detector's standardised difference, the total, and the rates per round.

    python tools/exact_rates_check.py OUT_DIR [SHOTS]
"""
import json
import sys
from pathlib import Path

import numpy as np
import stim

out = Path(sys.argv[1])
SHOTS = int(sys.argv[2]) if len(sys.argv) > 2 else 200000
CHUNK = 25000
ex = json.load(open("site/data/exact-detector-rates.json"))

rows = []
for m in ex["models"]:
    d, p = m["distance"], m["p"]
    c = stim.Circuit.generated("surface_code:rotated_memory_z", distance=d, rounds=d,
                               after_clifford_depolarization=p, before_round_data_depolarization=p,
                               before_measure_flip_probability=p, after_reset_flip_probability=p)
    coords = c.get_detector_coordinates()
    t = np.array([coords[i][2] for i in range(c.num_detectors)])
    rounds = sorted(set(t))
    rates = np.array(m["detector_rates"])
    counts = np.zeros(c.num_detectors, dtype=np.int64)
    per_shot_sum = per_shot_sq = 0.0
    sampler = c.compile_detector_sampler(seed=3)
    for start in range(0, SHOTS, CHUNK):                       # in chunks: d = 9 is 720 detectors a shot
        batch = sampler.sample(min(CHUNK, SHOTS - start))
        counts += batch.sum(0)
        totals = batch.sum(1).astype(np.float64)               # the detection events of each shot
        per_shot_sum += totals.sum()
        per_shot_sq += (totals ** 2).sum()
    share = counts / SHOTS
    z = (share - rates) / np.sqrt(rates * (1 - rates) / SHOTS)
    # the total's error bar needs the covariance between detectors, which share error mechanisms: the per-shot
    # totals carry it, where sqrt(sum p(1-p)/N) would assume independence and understate it
    mean_total = per_shot_sum / SHOTS
    var_total = per_shot_sq / SHOTS - mean_total ** 2
    sd_total = float(np.sqrt(var_total / SHOTS))
    sd_independent = float(np.sqrt((rates * (1 - rates)).sum() / SHOTS))
    rows.append({"distance": d, "p": p, "detectors": int(c.num_detectors),
                 "per_detector": {"max_abs_z": round(float(np.abs(z).max()), 3),
                                  "mean_z": round(float(z.mean()), 3),
                                  "share_beyond_3_sd": round(float((np.abs(z) > 3).mean()), 4)},
                 "total_detection_events": {
                     "exact": m["total_detection_events"], "sampled": round(float(share.sum()), 6),
                     "sampled_sd": round(sd_total, 6),
                     "sampled_sd_if_detectors_were_independent": round(sd_independent, 6),
                     "difference_in_sd": round(float((share.sum() - m["total_detection_events"]) / sd_total), 2)},
                 "rate_by_round": [{"round": int(r), "detectors": int((t == r).sum()),
                                    "exact": round(m["round_sums"][str(int(r))] / int((t == r).sum()), 6),
                                    "sampled": round(float(share[t == r].mean()), 6)} for r in rounds]})

res = {"what": ("PQCF's exact detector statistics of the six published memories against Stim's sampling of the same "
                "circuits: the largest standardised difference over the detectors, the total with the error bar the "
                "per-shot totals give (the detectors are correlated, so an independent one would understate it), "
                "and the rates per round"),
       "stim": stim.__version__, "shots": SHOTS, "models": rows,
       "largest_max_abs_z": max(r["per_detector"]["max_abs_z"] for r in rows),
       "largest_total_difference_in_sd": max(abs(r["total_detection_events"]["difference_in_sd"]) for r in rows)}
json.dump(res, open(out / "exact-rates-check.json", "w"), indent=1)
print(json.dumps({f"d{r['distance']} p{r['p']}": {"detectors": r["detectors"],
                                                  "max|z|": r["per_detector"]["max_abs_z"],
                                                  "mean z": r["per_detector"]["mean_z"],
                                                  "total in sd": r["total_detection_events"]["difference_in_sd"]}
                  for r in rows}, indent=1))
