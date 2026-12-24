"""Gather PQCF's exact per-round profiles of the calibrated models into one file (reproduce/noise.md, "Which knob
moved, from exact profiles").

tools/profile_models.py writes the factors and the 24 models; PQCF's examples/lean/detector_rates.erl computes each
model's per-round sums in exact rationals. This keeps, per memory, the nominal profile (from
site/data/exact-detector-rates.json) and each raised parameter's factor and profile: the per-round rate over its mean
across the rounds.

    python tools/exact_profiles.py FACTORS_JSON PQCF_OUTPUT_DIR site/data/exact-profiles.json
"""
import json
import sys
from pathlib import Path

import stim

factors = json.load(open(sys.argv[1]))["factors"]
rates_dir, out = Path(sys.argv[2]), Path(sys.argv[3])
nominal = {(m["distance"], m["p"]): m for m in json.load(open("site/data/exact-detector-rates.json"))["models"]}
KNOBS = ["after_clifford_depolarization", "before_round_data_depolarization",
         "before_measure_flip_probability", "after_reset_flip_probability"]


def per_round(d, p, round_sums):
    c = stim.Circuit.generated("surface_code:rotated_memory_z", distance=d, rounds=d,
                               after_clifford_depolarization=p, before_round_data_depolarization=p,
                               before_measure_flip_probability=p, after_reset_flip_probability=p)
    co = c.get_detector_coordinates()
    counts = {}
    for i in range(c.num_detectors):
        counts[int(co[i][2])] = counts.get(int(co[i][2]), 0) + 1
    rates = [round_sums[str(r)] / counts[r] for r in sorted(counts)]
    mean = sum(rates) / len(rates)
    return [x / mean for x in rates]


models = []
for key, row in factors.items():
    d, p = int(key[1:key.index("_")]), float(key[key.index("_p") + 2:])
    entry = {"distance": d, "p": p, "profiles": {"nominal": per_round(d, p, nominal[(d, p)]["round_sums"])},
             "factor_for_plus_20_percent": {}}
    for knob in KNOBS:
        j = json.load(open(rates_dir / f"profile_d{d}_p{str(p)[2:]}_{knob}.json"))
        entry["profiles"][knob] = per_round(d, p, j["round_sums"])
        entry["factor_for_plus_20_percent"][knob] = row[knob]
    models.append(entry)
json.dump({"what": ("the per-round profile (per-round rate over its mean across the rounds) of each memory and of each "
                    "circuit-noise parameter raised by the factor that lifts the model's expected total by 20 %; the "
                    "round sums are PQCF's exact ones (pq_qec), the factors from the model's expected total"),
           "models": sorted(models, key=lambda m: (m["distance"], m["p"]))}, open(out, "w"), indent=1)
print(f"{out}: {len(models)} memories")
