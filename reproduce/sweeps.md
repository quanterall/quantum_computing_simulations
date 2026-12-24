# Reproducing the repetition-code sweep

On quanterall.com ([#sweeps](https://quanterall.com/#sweeps)): the logical error rate of repetition codes of distance
3, 5, 7 and 9 against the physical error rate, 22 values of p for each, with a seeded Monte Carlo beside the exact
values. The published data: [site/data/repetition-sweep.csv](../site/data/repetition-sweep.csv) (88 rows).

## What was computed, and what you can recompute

The published sweep ([tools/repetition_sweep.py](../tools/repetition_sweep.py)) ran on the simulation engine we built
for the EU project TechUPGRADE, which is not public. Each row has:

- **logical_exact:** every one of the 2^d bit-flip patterns sent through the code's syndrome circuit on that engine,
  weighted by its probability, and decoded;
- **logical_closed_form:** the binomial sum over k > d/2 of C(d, k) p^k (1 − p)^(d − k);
- **the Monte Carlo columns:** one seeded binomial draw of 100,000 shots per point.

[tools/repetition_sweep_check.py](../tools/repetition_sweep_check.py) recomputes every column with public code only
(Python and NumPy): the exhaustive sum over the 2^d patterns with the minimum-weight (majority) decoder, the closed
form, and the Monte Carlo draws with the same seed in the same order. It compares each with the published CSV.

## What you need

Docker (or Python 3.9+ with NumPy) and git. Nothing else; it takes seconds.

## Steps

```sh
git clone https://github.com/quanterall/quantum_computing_simulations.git
cd quantum_computing_simulations
git checkout 3c31766
docker run --rm -v "$PWD":/w -w /w python:3.12-slim \
  sh -c 'pip install -q numpy==1.26.4 && python tools/repetition_sweep_check.py site/data/repetition-sweep.csv'
```

`git checkout 3c31766` **reproduces the published run**: the commit this page was tested at. To **run the latest**
version, leave it out; the results must still be the published ones.

(With Python and NumPy installed: `python3 tools/repetition_sweep_check.py site/data/repetition-sweep.csv`.)

## What you should see

```
88 rows (distances 3, 5, 7, 9, 22 values of p each)
logical_exact:       largest relative difference from the published value 3.9e-11
logical_closed_form: largest relative difference from the published value 3.9e-11
Monte Carlo failures: 88 of 88 equal to the published counts
PASS: the published sweep is reproduced
```

- The relative differences of about 4e-11 are the rounding of the published values, which carry 11 significant
  digits.
- The Monte Carlo counts are equal exactly: the same seed, the same draws. NumPy versions with the same `Generator`
  stream (1.17 and later) give the same counts.

## The chart

`tools/repetition_sweep.py` also drew [site/data/repetition-sweep.svg](../site/data/repetition-sweep.svg) from the same
rows; it needs the TechUPGRADE engine for its first column and is kept as the record of the published run.

## Exact values, and the identity behind the two columns

The sweep's `logical_exact` column enumerates the error patterns and `logical_closed_form` evaluates the binomial
tail; the page compares them at its 22 rates, in floating point, and reports the worst difference. They are the same
polynomial in p, and PQCF makes that a statement about every p rather than an agreement at 22 points.

PQCF (branch `qec/exact-tests`: `pq_qec:repetition_failure/1`, `pq_lean:repetition_failure/2`) expands the
enumeration, evaluates it in exact rationals at the rates of this CSV, and writes
[site/data/repetition-exact.json](../site/data/repetition-exact.json); Lean checks the identity. The images and the
run are in `examples/lean/REPRODUCE.md` there:

```sh
git clone -b qec/exact-tests https://github.com/quanterall/pqcf.git ../pqcf
(cd ../pqcf && LEAN_CHECK_SRC=../erlang-lean4 DEMO=repetition_values sh examples/lean/run.sh)
```

| distance | logical failure probability, exactly |
| --- | --- |
| 3 | 3p² − 2p³ |
| 5 | 10p³ − 15p⁴ + 6p⁵ |
| 7 | 35p⁴ − 84p⁵ + 70p⁶ − 20p⁷ |
| 9 | 126p⁵ − 420p⁶ + 540p⁷ − 315p⁸ + 70p⁹ |

Lean proves the enumeration over the 2^d patterns equal to the binomial closed form at every distance this page
publishes: 4, 16 and 64 patterns in under three seconds each, and the 256 patterns of d = 9 in about 15 minutes of
the kernel's time. A wrong enumeration, one pattern short, comes back invalid.

[tools/repetition_exact_check.py](../tools/repetition_exact_check.py) then compares those exact values with this
page's columns ([site/data/repetition-exact-check.json](../site/data/repetition-exact-check.json)):

```sh
docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -v "$PWD":/repo:ro -v "$PWD/out":/out \
  -w /repo qcs-tools python tools/repetition_exact_check.py /out
diff site/data/repetition-exact-check.json out/repetition-exact-check.json
```

- The exact values equal an independent recomputation of the binomial tail in Python's fractions, exactly, at all 88
  rows.
- Against the two float columns the largest relative difference is 1.9e-5, at d = 9, p = 0.0106704. That is this
  CSV's own `p` column, printed to six significant digits while the sweep computed its floats at the full rate; the
  arithmetic is not what differs. A sweep published with the rates at full precision would compare at machine
  precision instead, and that is worth doing when the sweep is next regenerated.
- The Monte Carlo column, read against the exact value, is within 2.86 standard errors over the 88 rows, mean 0.09,
  none beyond three.

## Tested

From a fresh clone on 15 November 2026, in `python:3.12-slim` with NumPy 1.26.4: PASS, all 88 rows.

The exact values and the identity added on 24 December 2026: PQCF on branch `qec/exact-tests` with lean-check, and
the comparison in the tools image, reproduced identically.
