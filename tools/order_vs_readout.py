"""A reversed detector order against a real readout change (reproduce/noise.md, "Relabeling against a readout change").

Both faults raise the first-minus-final-round contrast, so that test alone cannot say whether an instrument needs
recalibrating or the detector labels need fixing. Rotated surface-code memories (rounds = d, all four circuit-noise
parameters at p), Stim; 512 deployment shots against 20,000 nominal ones, no logical outcomes. Three scenarios:
the nominal sample read in reversed detector order, and the same circuit with the measurement flip probability
raised to f*p (correct order), f = 1.25, 1.5, 2. Statistics, each tested against a 1 % false-alarm threshold taken
from 100 samples of the nominal circuit:

  first_minus_final_round  the contrast of reproduce/noise.md, in nominal standard deviations (two-sided)
  total_detection_events   all detector counts summed (one-sided, up)      - invariant under any relabeling
  sorted_round_sums        per-round sums, sorted, largest deviation       - invariant under any relabeling

A relabeling is a permutation of the detectors, so it leaves the last two statistics at their nominal values
exactly, not approximately; a readout change moves them. Everything is seeded.

    python tools/order_vs_readout.py OUT_DIR
"""
import json
import sys
from pathlib import Path

import numpy as np
import stim

out = Path(sys.argv[1])
TRIALS, SHOTS, REF = 100, 512, 20000
FACTORS = (1.25, 1.5, 2.0)
NAMES = ["first_minus_final_round", "total_detection_events", "sorted_round_sums"]


def circuit(d, p, p_measure):
    return stim.Circuit.generated("surface_code:rotated_memory_z", distance=d, rounds=d,
                                  after_clifford_depolarization=p, before_round_data_depolarization=p,
                                  before_measure_flip_probability=p_measure, after_reset_flip_probability=p)


rows = []
for d in (5, 7, 9):
    for p in (0.003, 0.006):
        c = circuit(d, p, p)
        coords = c.get_detector_coordinates()
        t = np.array([coords[i][2] for i in range(c.num_detectors)])
        rounds = sorted(set(t))
        ref = c.compile_detector_sampler(seed=0).sample(REF)
        round_ref = np.array([ref[:, t == r].sum(1) for r in rounds])       # rounds x REF, per-shot sums
        contrast_ref = round_ref[0] - round_ref[-1]
        total_ref = ref.sum(1)
        sorted_ref = np.sort(round_ref.mean(1))
        sorted_sd = np.sort(np.sqrt(round_ref.var(1)))

        def stats(x):
            k = len(x)
            rs = np.array([x[:, t == r].sum(1).mean() for r in rounds])
            return [(rs[0] - rs[-1] - contrast_ref.mean()) / np.sqrt(contrast_ref.var() / k),
                    (x.sum(1).mean() - total_ref.mean()) / np.sqrt(total_ref.var() / k),
                    np.abs((np.sort(rs) - sorted_ref) / (sorted_sd / np.sqrt(k))).max()]

        null = np.array([stats(c.compile_detector_sampler(seed=100 + i).sample(SHOTS)) for i in range(TRIALS)])
        # two-sided for the contrast (a relabeling can push it either way), one-sided up for the other two
        thr = [float(np.quantile(np.abs(null[:, 0]), 0.99)), float(np.quantile(null[:, 1], 0.99)),
               float(np.quantile(null[:, 2], 0.99))]

        def alarms(a):
            return np.column_stack([np.abs(a[:, 0]) > thr[0], a[:, 1] > thr[1], a[:, 2] > thr[2]])

        def summarise(a):
            al = alarms(a)
            # the rule: contrast fires and the invariant statistics do not -> relabeling; they fire too -> physical
            return {"mean_z": {nm: round(float(a[:, i].mean()), 2) for i, nm in enumerate(NAMES)},
                    "alarm": {nm: float(al[:, i].mean()) for i, nm in enumerate(NAMES)},
                    "called_relabeling": float((al[:, 0] & ~al[:, 1] & ~al[:, 2]).mean()),
                    "called_physical": float((al[:, 1] | al[:, 2]).mean())}

        samples = {"nominal": null}
        rev = np.array([stats(c.compile_detector_sampler(seed=100 + i).sample(SHOTS)[:, ::-1]) for i in range(TRIALS)])
        samples["reversed_order"] = rev
        for f in FACTORS:
            cf = circuit(d, p, p * f)
            samples[f"readout_x{f:g}"] = np.array(
                [stats(cf.compile_detector_sampler(seed=500 + i).sample(SHOTS)) for i in range(TRIALS)])

        rows.append({"d": d, "p": p, "detectors": int(c.num_detectors),
                     "thresholds": {nm: round(thr[i], 2) for i, nm in enumerate(NAMES)},
                     "nominal_firing_rate_by_round": [round(float(ref[:, t == r].mean()), 4) for r in rounds],
                     "invariants_identical_under_reversal": bool(
                         np.array_equal(null[:, 1:], rev[:, 1:])),
                     "scenarios": {k: summarise(v) for k, v in samples.items()}})
        print(json.dumps(rows[-1]))

res = {"what": ("a reversed detector order against a raised measurement flip probability, 512 deployment shots "
                "against 20,000 nominal shots: for each scenario the mean statistic in nominal standard deviations, "
                "the share of 100 trials above each 1 % false-alarm threshold, and the share the joint rule calls "
                "a relabeling or a physical change"),
       "stim": stim.__version__, "trials": TRIALS, "shots": SHOTS, "reference_shots": REF,
       "readout_factors": list(FACTORS), "rows": rows}
json.dump(res, open(out / "order-vs-readout.json", "w"), indent=1)
