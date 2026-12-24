"""The demo engine against PQCF's exact probabilities (reproduce/demos.md, "Exact probabilities").

site/data/demo-exact-probabilities.json holds the exact outcome probability of every published demo circuit,
computed by PQCF (pq_qubit) in exact arithmetic over Q(i)[sqrt 2] and certified by Lean. This compares them with the
NumPy engine two ways:

- a seeded sample of the same circuits through qsim's engine (`engine.run` with a seeded generator), so the numbers
  below are reproducible: each outcome's share against its exact probability, in standard errors;
- one call of each demo function itself (`qsim.demos`, which seeds nothing), for the two statements a sample can
  refute outright: an outcome of probability zero that appears, or one of probability one that does not.

The circuits are transcribed from qsim/qsim/demos.py, which the demo functions themselves run.

The two sides label an outcome differently: PQCF writes the measured qubits in order (qubit 0 first, as `pq_qubit`
defines its basis index), the engine prints the register with qubit 0 last. Bell and Grover cannot show it, their
distributions being symmetric in the two qubits; Shor-15 can, and does, so the engine's keys are reversed into
PQCF's order and `refuted_without_reversing_the_engine_keys` records which demo pins the convention.

    python tools/demo_exact_check.py OUT_DIR [SHOTS]
"""
import json
import sys
from math import sqrt
from pathlib import Path

import numpy as np
from qsim import demos, engine

out = Path(sys.argv[1])
SHOTS = int(sys.argv[2]) if len(sys.argv) > 2 else 200000
SEED = 20261224
exact = {d["demo"]: d for d in json.load(open("site/data/demo-exact-probabilities.json"))["demos"]}

# the published circuits (qsim/qsim/demos.py), and how many of the low qubits each demo reports
CIRCUITS = {
    "bell": (2, lambda c: c.h(0).cx(0, 1), 2),
    "grover": (2, lambda c: c.h(0).h(1).cz(0, 1).h(0).h(1).z(0).z(1).cz(0, 1).h(0).h(1), 2),
    "shor15": (7, lambda c: c.h(0).h(1).h(2).x(3)
               .cswap(0, 3, 4).cswap(0, 4, 5).cswap(0, 5, 6).cx(0, 3).cx(0, 4).cx(0, 5).cx(0, 6)
               .cswap(1, 4, 6).cswap(1, 3, 5)
               .swap(0, 2).h(0).cp(0, 1, -np.pi / 2).h(1).cp(0, 2, -np.pi / 4).cp(1, 2, -np.pi / 2).h(2), 3),
}

rows = []
for name, (n, build, read) in CIRCUITS.items():
    counts, _ = engine.run(n, SHOTS, build, np.random.default_rng(SEED))
    sampled = {}
    for bits, m in counts.items():
        key = bits[-read:][::-1]                       # the reported register, reversed into PQCF's order
        sampled[key] = sampled.get(key, 0) + m
    total = sum(sampled.values())
    p = {k: v["decimal"] for k, v in exact[name]["probability"].items()}
    outcomes = []
    for bits, prob in sorted(p.items()):
        share = sampled.get(bits, 0) / total
        se = sqrt(prob * (1 - prob) / total) if 0 < prob < 1 else 0.0
        outcomes.append({"outcome": bits, "exact": prob, "share": round(share, 6),
                         "z": round((share - prob) / se, 2) if se else None})
    # the demo function itself, unseeded: only the claims that no sample of any size may contradict
    raw = getattr(demos, name)(SHOTS)["counts"]
    demo_counts = {bits[::-1]: m for bits, m in raw.items()}
    demo_total = sum(demo_counts.values())
    rows.append({"demo": name, "shots": total, "outcomes": outcomes,
                 "max_abs_z": max([abs(o["z"]) for o in outcomes if o["z"] is not None], default=None),
                 "impossible_but_seen": sorted(b for b, q in p.items() if q == 0 and demo_counts.get(b, 0) > 0),
                 "certain_but_missing": sorted(b for b, q in p.items()
                                               if q == 1 and demo_counts.get(b, 0) < demo_total),
                 "refuted_without_reversing_the_engine_keys":
                     any(p.get(b, 0.0) == 0 and m > 0 for b, m in raw.items())})

res = {"what": ("the demo circuits against PQCF's exact probabilities: a seeded sample of each through qsim's "
                "engine in standard errors, and one call of each demo function for the probabilities of zero and "
                "one that a sample could refute"),
       "shots": SHOTS, "seed": SEED, "demos": rows,
       "any_refuted": any(r["impossible_but_seen"] or r["certain_but_missing"] for r in rows)}
json.dump(res, open(out / "demo-exact-check.json", "w"), indent=1)
print(json.dumps({r["demo"]: {"max_abs_z": r["max_abs_z"], "refuted": bool(r["impossible_but_seen"] or r["certain_but_missing"]),
                              "refuted_unreversed": r["refuted_without_reversing_the_engine_keys"]} for r in rows}))
