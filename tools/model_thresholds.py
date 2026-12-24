"""Thresholds from the error model instead of from nominal samples (reproduce/noise.md, "Thresholds from the model").

The deployment tests of "Relabeling against a readout change" compare 512 shots with a 20,000-shot reference and
set each 1 % threshold from 100 nominal samples. Here the reference is the model itself: PQCF's exact mean and
variance of the per-shot total and of the first-minus-final-round contrast (site/data/exact-moments.json,
pq_qec:linear_variance/2), so a 512-shot mean has a standard error known exactly, and the threshold is the normal
quantile of it - 2.326 standard errors one-sided for the total, 2.576 two-sided for the contrast. The normal shape is
an approximation (a mean of 512 shots); the mean and the variance are not.

What this measures, per memory:
- the false-alarm rate those thresholds actually give, on 2,000 nominal deployment samples, to show the
  approximation holds at the 1 % they are meant for;
- the detection rates for the faults of the published section (the reversed detector order, the readout increased
  to 1.25, 1.5 and 2 times p) on 100 trials, beside the published ones with sampled thresholds;
- the real false-alarm rate of the published procedure itself - a 20,000-shot reference and the 99th percentile of
  100 nominal samples - over 10 independent replications of it, each tried on 1,000 fresh nominal samples. That is
  what decides whether the two sets of detection rates can be compared at all.

    python tools/model_thresholds.py OUT_DIR
"""
import json
import re
import sys
from math import sqrt
from pathlib import Path

import numpy as np
import stim

out = Path(sys.argv[1])
SHOTS, NULL_TRIALS, TRIALS = 512, 2000, 100
REPLAYS, REPLAY_TEST = 10, 1000
Z_ONE, Z_TWO = 2.3263478740408408, 2.5758293035489004          # the normal's 99 % and 99.5 % quantiles
FACTORS = (1.25, 1.5, 2.0)
moments = json.load(open("site/data/exact-moments.json"))["models"]
published = {(r["d"], r["p"]): r for r in json.load(open("site/data/order-vs-readout.json"))["rows"]}


def circuit(d, p, p_measure):
    return stim.Circuit.generated("surface_code:rotated_memory_z", distance=d, rounds=d,
                                  after_clifford_depolarization=p, before_round_data_depolarization=p,
                                  before_measure_flip_probability=p_measure, after_reset_flip_probability=p)


rows = []
for m in moments:
    d, pp = map(int, re.match(r"surface_d(\d+)_p(\d+)", m["model"]).groups())
    p = pp / 1000
    total_mu, total_sd = m["total"]["mean"], sqrt(m["total"]["variance"] / SHOTS)
    con_mu, con_sd = m["first_minus_final_round"]["mean"], sqrt(m["first_minus_final_round"]["variance"] / SHOTS)
    c = circuit(d, p, p)
    co = c.get_detector_coordinates()
    t = np.array([co[i][2] for i in range(c.num_detectors)])
    first, final = t == min(t), t == max(t)

    def stats(x):
        total = x.sum(1).mean()
        contrast = (x[:, first].sum(1) - x[:, final].sum(1)).mean()
        return (total - total_mu) / total_sd, (contrast - con_mu) / con_sd

    def alarms(z):
        return z[0] > Z_ONE, abs(z[1]) > Z_TWO

    nominal = c.compile_detector_sampler(seed=7000)
    null = np.array([alarms(stats(nominal.sample(SHOTS))) for _ in range(NULL_TRIALS)])
    cases = {"reversed_order": [alarms(stats(c.compile_detector_sampler(seed=100 + i).sample(SHOTS)[:, ::-1]))
                                for i in range(TRIALS)]}
    for f in FACTORS:
        cf = circuit(d, p, p * f)
        cases[f"readout_x{f:g}"] = [alarms(stats(cf.compile_detector_sampler(seed=500 + i).sample(SHOTS)))
                                    for i in range(TRIALS)]
    # the published procedure (tools/order_vs_readout.py), replayed: its threshold, then its real false-alarm rate
    replays = []
    for r in range(REPLAYS):
        smp = c.compile_detector_sampler(seed=90000 + 1000 * r)
        ref = np.concatenate([smp.sample(5000).sum(1) for _ in range(4)]).astype(float)
        mu, var = ref.mean(), ref.var()
        z = lambda x: (x.sum(1).mean() - mu) / np.sqrt(var / SHOTS)
        thr = np.quantile([z(smp.sample(SHOTS)) for _ in range(100)], 0.99)
        replays.append(float(np.mean([z(smp.sample(SHOTS)) > thr for _ in range(REPLAY_TEST)])))
    pub = published[(d, p)]["scenarios"]
    detection = {}
    for k, v in cases.items():
        a = np.array(v)
        detection[k] = {"total": float(a[:, 0].mean()), "contrast": float(a[:, 1].mean()),
                        "published_total": pub[k]["alarm"]["total_detection_events"],
                        "published_contrast": pub[k]["alarm"]["first_minus_final_round"]}
    rows.append({"d": d, "p": p,
                 "exact": {"total_mean": total_mu, "total_sd_per_shot": round(sqrt(m["total"]["variance"]), 6),
                           "contrast_mean": con_mu,
                           "contrast_sd_per_shot": round(sqrt(m["first_minus_final_round"]["variance"]), 6)},
                 "false_alarm_on_2000_nominal_samples": {"total": float(null[:, 0].mean()),
                                                         "contrast": float(null[:, 1].mean()), "target": 0.01},
                 "published_procedure_real_false_alarm": {"replications": REPLAYS, "fresh_samples_each": REPLAY_TEST,
                                                          "mean": round(float(np.mean(replays)), 4),
                                                          "min": min(replays), "max": max(replays)},
                 "detection_on_100_trials": detection})
    print(json.dumps({"d": d, "p": p, "false_alarm": rows[-1]["false_alarm_on_2000_nominal_samples"],
                      "published_real": rows[-1]["published_procedure_real_false_alarm"]["mean"]}), flush=True)

res = {"what": ("1 % thresholds from the exact moments of each model, their false-alarm rate on 2,000 nominal "
                "deployment samples of 512 shots, and their detection rates beside the published ones, which set "
                "the thresholds from 100 nominal samples"),
       "stim": stim.__version__, "shots": SHOTS, "nominal_samples": NULL_TRIALS, "trials": TRIALS, "rows": rows,
       "pooled_false_alarm": {"total": round(float(np.mean([r["false_alarm_on_2000_nominal_samples"]["total"] for r in rows])), 4),
                              "contrast": round(float(np.mean([r["false_alarm_on_2000_nominal_samples"]["contrast"] for r in rows])), 4)},
       "published_procedure_pooled_real_false_alarm":
           round(float(np.mean([r["published_procedure_real_false_alarm"]["mean"] for r in rows])), 4)}
json.dump(res, open(out / "model-thresholds.json", "w"), indent=1)
