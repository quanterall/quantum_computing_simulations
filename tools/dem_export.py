"""The detector error model of a published memory, as Stim's flattened text (reproduce/noise.md, "Exact rates").

The model is what PQCF then reads (pq_qec:from_dem/1) to compute the detectors' firing probabilities exactly; the
text is the artifact both sides agree on, so the probabilities are the decimals written in it.

    python tools/dem_export.py OUT_DIR [DISTANCE] [P]
"""
import sys
from pathlib import Path

import stim

out = Path(sys.argv[1])
d = int(sys.argv[2]) if len(sys.argv) > 2 else 5
p = float(sys.argv[3]) if len(sys.argv) > 3 else 0.006
c = stim.Circuit.generated("surface_code:rotated_memory_z", distance=d, rounds=d,
                           after_clifford_depolarization=p, before_round_data_depolarization=p,
                           before_measure_flip_probability=p, after_reset_flip_probability=p)
dem = c.detector_error_model(decompose_errors=False, flatten_loops=True)
name = f"surface_d{d}_p{str(p).replace('0.', '')}.dem"
header = (f"# {name}: the detector error model of a rotated surface-code memory, Stim {stim.__version__}\n"
          f"# distance {d}, rounds {d}, all four circuit-noise parameters at p = {p}; flattened, not decomposed\n"
          f"# written by tools/dem_export.py; read by PQCF (pq_qec:from_dem/1) for the exact rates\n")
(out / name).write_text(header + str(dem) + "\n")
print(f"{name}: {dem.num_detectors} detectors, {sum(1 for i in dem if i.type == 'error')} error mechanisms")
