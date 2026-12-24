# Reproducing the surface code under circuit noise

On quanterall.com ([#noise](https://quanterall.com/#noise)): surface-code memories of distance 3, 5 and 7 under
circuit-level noise (p from 0.1 % to 1.2 %), sampled by QxStab, our stabilizer simulator on the Erlang virtual
machine, and by Stim; both decoded by PyMatching; the logical error per round compared. The published data:
[site/data/surface-circuit-noise.csv](../site/data/surface-circuit-noise.csv) and its chart.

## What you need

- Docker, git, and about 4 GB of disk for two images: the service ([quanterall_quantum/](../quanterall_quantum),
  Elixir, with QxStab) and the tools ([tools/Dockerfile](../tools/Dockerfile): Stim 1.16.0, PyMatching 2.4.0, Qiskit
  2.6.1, Qiskit Aer 0.18.2 and NumPy, at the versions of the published results).
- Any Linux machine. The published run was on aarch64.

## Steps

```sh
git clone https://github.com/quanterall/quantum_computing_simulations.git
cd quantum_computing_simulations
git checkout 3c31766
docker build -t quanterall-quantum quanterall_quantum
docker build -t qcs-tools -f tools/Dockerfile .
mkdir -p bench out
# 1. on the BEAM: the noisy memories sampled by QxStab (study), state-vector timings (sv), stabilizer timings (stab)
for job in study sv stab; do
  docker run --rm --memory=1g -v "$PWD/tools":/tools:ro -v "$PWD/bench":/bench -w /app quanterall-quantum \
    mix run --no-start /tools/beam_runs.exs $job /bench
done
# 2. the same circuits sampled by Stim, both samples decoded by PyMatching, and the benchmarks' other programs
docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -v "$PWD":/repo:ro -v "$PWD/bench":/bench -v "$PWD/out":/out \
  -w /repo qcs-tools python tools/stab_study.py /bench /out
```

`git checkout 3c31766` **reproduces the published run**: the commit this page was tested at. To **run the latest**
version, leave it out; the results must still be the published ones.

- The image builds take about 2 minutes (the service) and 5 (the tools: on aarch64, Stim and PyMatching compile from
  source).
- Step 1 takes about 4.5 minutes; step 2 about 2. `--memory=1g` gives the BEAM the published run's limit (it matters
  only for the benchmarks' timings).
- The same pipeline writes the benchmarks' data too ([benchmarks.md](benchmarks.md)).

## What you should see

Step 1 prints one line per memory (`surface_d3_p0.001: 100000 shots in ... ms`, 21 of them) and the timings. Step 2
writes to `out/`: `surface-circuit-noise.csv` and `.svg`, `benchmarks.csv` and `.json`, and ends with
`done: stim 1.16.0, pymatching 2.4.0`. On the way it prints the statistical comparison of the two samplers'
detection events (`detector_max_abs_z`, ...).

## How to compare with the published results

```sh
diff site/data/surface-circuit-noise.csv out/surface-circuit-noise.csv
```

- **Every count must be equal:** QxStab's and Stim's failures, logical error rates, per-round rates and detection
  rates, on all 21 rows. Both samplers are seeded, and decoding is deterministic. Only the two timing columns
  (`beam_ms`, `stim_ms`) differ.
- Stim's samples are the same for the same seed, Stim version and machine architecture; on another architecture its
  counts may differ within their statistical errors (the `_err` columns), while QxStab's stay equal.
- The chart `out/surface-circuit-noise.svg` is drawn from the counts and is then identical too.

## Exact tests

The page also reports exact tests of QxStab against Stim ([tools/stim_exact.py](../tools/stim_exact.py)): exact
two-sided binomial tests of the two samplers' counts, detector by detector. After step 1 (8 seconds):

```sh
docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -v "$PWD":/repo:ro -v "$PWD/bench":/bench -v "$PWD/out":/out \
  -w /repo qcs-tools python tools/stim_exact.py /bench /out
diff site/data/stim-agreement.json out/stim-agreement.json
```

The p-values are computed in exact integer arithmetic, as PQCF's `pq_mc` computes them: the smaller tail of
Binomial(n, 1/2) is a sum of binomial coefficients over 2^n, so each p-value is one rational and nothing is rounded
before it is printed. SciPy's `binomtest` runs beside it on every test as a cross-check, and
`scipy_max_relative_difference` in the result reports the largest difference between them. At the sizes here that
difference has been below 1e-12, so this is a change of method and not of any conclusion; what it buys is that the
smallest p-values, which the summary leans on, no longer depend on a floating-point tail.

The published [site/data/stim-agreement.json](../site/data/stim-agreement.json) was produced before this change,
with SciPy's p-values, and is regenerated at the next full run of step 1; its numbers agree with the exact ones to
the difference above. A run of this page now therefore matches the published file in every field but the new
`method` and `scipy_max_relative_difference` entries.

## Detector order on 512 shots

A data-handling fault that a count of all detection events cannot see: the detector order reversed (detector i read
as n − 1 − i). The total stays the same; the individual counts change. [tools/order_check.py](../tools/order_check.py)
asks which statistics catch it on only 512 deployment shots compared with 20,000 nominal ones, Stim sampling rotated
memories of distance 5, 7 and 9 (`rounds = d`, all four circuit-noise parameters at p). Each threshold is set at 1 %
false alarms from 100 samples without the reversal. That is the rate the procedure aims at; its real rate is about 2 %, because a 99th percentile taken from 100 samples is little more than their largest value (see [Thresholds from the model](#thresholds-from-the-model)). After the tools image is built (a few seconds to run):

```sh
docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -v "$PWD":/repo:ro -v "$PWD/out":/out \
  -w /repo qcs-tools python tools/order_check.py /out
diff site/data/detector-order-check.json out/detector-order-check.json
```

The result, [site/data/detector-order-check.json](../site/data/detector-order-check.json), must be identical (the
samples are seeded). Share of 100 trials in which each statistic caught the reversal:

| statistic, 512 shots against 20,000 nominal | d = 5, p = 0.3 % / 0.6 % | d = 7 | d = 9 |
| --- | --- | --- | --- |
| largest per-detector standardized difference | 13 % / 16 % | 4 % / 11 % | 7 % / 14 % |
| largest per-round difference (detectors summed per round) | 48 % / 66 % | 77 % / 100 % | 100 % / 100 % |
| first round minus final round, one contrast | 74 % / 98 % | 98 % / 100 % | 100 % / 100 % |
| mean matching weight under the nominal error model | 2 % / 1 % | 1 % / 1 % | 1 % / 1 % |
| with logical outcomes: decoded failures (PyMatching) | 100 % / 100 % | 100 % / 100 % | 100 % / 100 % |

- The reversal swaps the first round's detectors with the final round's (built from the data-qubit measurements),
  which fire at different rates: at d = 5, p = 0.6 %, about 34 times in 512 shots per detector in the first round,
  42-45 in the middle rounds, 26 in the final round. The middle rounds land on rounds with nearly the same rates.
- So the largest per-detector difference, taken over 120-720 detectors, rarely sees it; the per-round sums do, and
  the single first-minus-final contrast best. The matching weight does not: the reversal maps the matching graph
  nearly onto itself.
- With outcomes, the nominal decoder settles it: at d = 5, p = 0.6 %, about 12 decoded failures in 512 shots become
  about 197.
- On the same 512 shots read both ways, comparing counts for equality catches it at once: 114 of the 120 detector
  counts change at d = 5, p = 0.6 %.
- A reversed bit order within the bytes of shot-packed records (how QxStab writes its samples) permutes shots, not
  detectors: with a multiple of 8 shots no count changes, and none of these statistics can see it, nor need to.

## Relabeling against a readout change

The contrast above fires on a reversed detector order, but also on a real increase in readout noise: both lift the
final round's detectors relative to the first round's. Telling the two apart matters where an agent, or an operator,
decides whether to recalibrate an instrument or to fix the labels.
[tools/order_vs_readout.py](../tools/order_vs_readout.py) compares the reversal with the same circuit at a
measurement flip probability raised to 1.25, 1.5 and 2 times p, in the same setting (512 deployment shots against
20,000 nominal, detector data only, thresholds at 1 % false alarms from 100 nominal samples; the real rate of that
procedure is about 2 %, as [Thresholds from the model](#thresholds-from-the-model) measures):

```sh
docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -v "$PWD":/repo:ro -v "$PWD/out":/out \
  -w /repo qcs-tools python tools/order_vs_readout.py /out
diff site/data/order-vs-readout.json out/order-vs-readout.json
```

The result, [site/data/order-vs-readout.json](../site/data/order-vs-readout.json), must be identical (the samples are
seeded). A relabeling is a permutation of the detectors, so any statistic that depends on their counts only as a
multiset is left at its nominal value exactly, not approximately; a readout change moves it. Two such statistics,
with the share of 100 trials above their thresholds:

| statistic, 512 shots against 20,000 nominal | reversed order | readout 1.25 p | 1.5 p | 2 p |
| --- | --- | --- | --- | --- |
| first round minus final round (signed, in nominal sigma), d = 5, p = 0.6 % | -4.7 | -0.7 | -1.7 | -3.5 |
| total detection events, d = 5, p = 0.6 % | identical to nominal | 39 % | 91 % | 100 % |
| total detection events, d = 9, p = 0.6 % | identical to nominal | 88 % | 100 % | 100 % |
| per-round sums, sorted, d = 5, p = 0.6 % | identical to nominal | 12 % | 61 % | 99 % |
| per-round sums, sorted, d = 9, p = 0.6 % | identical to nominal | 62 % | 100 % | 100 % |

- The sign of the contrast does not separate them: the readout increase makes it negative too, because the final
  round's detectors, built from the data-qubit measurements, take more of the added measurement error than the first
  round's.
- The total is the better of the two invariants, and the cheapest. So the rule: the contrast fires and the total is
  at its nominal value, a relabeling; the contrast fires and the total is up, a physical change. Over the 100 trials
  it calls the reversal a relabeling in 96-98 % at p = 0.6 % (71 % at d = 5, p = 0.3 %, where the contrast itself is
  weaker), and calls a readout increase of 1.5 p or more physical in 92-100 %, except at d = 5, p = 0.3 %, where it
  reaches 62 %.
- It proves a physical change, not a relabeling: a fault that leaves the total alone would also pass. And 512 shots
  bound what it can resolve, a readout increase of about 1.25 p being near the limit (39-88 % by distance at
  p = 0.6 %, 9-79 % at p = 0.3 %).
- The reference is itself a 20,000-shot sample, which adds noise to every comparison here. Each detector's firing
  probability under the nominal error model can instead be computed exactly, and so can the expected total.

## Which knob moved

The total says that a change is physical, not which parameter moved. [tools/round_profile.py](../tools/round_profile.py)
asks what the shape of the per-round profile adds: each of the four circuit-noise parameters is raised in turn, by
bisection to the same 20 % rise in the total detection-event rate, so size carries no information and only shape can
separate them. The profile is the per-round firing rate over its mean across the rounds; a 512-shot sample is
assigned to the candidate profile, scaled to the sample's own level, with the smallest chi-square.

```sh
docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -v "$PWD":/repo:ro -v "$PWD/out":/out \
  -w /repo qcs-tools python tools/round_profile.py /out
diff site/data/round-profile.json out/round-profile.json
```

The result, [site/data/round-profile.json](../site/data/round-profile.json), must be identical. The profiles at
d = 5, p = 0.6 %, with the factor each parameter needed:

| raised parameter | factor | first round | middle rounds | final round |
| --- | --- | --- | --- | --- |
| none (nominal) | - | 0.84 | 1.11-1.12 | 0.69 |
| `after_reset_flip_probability` | 2.39 | 1.03 | 1.07-1.09 | 0.66 |
| `before_measure_flip_probability` | 2.48 | 0.77 | 1.07-1.08 | 0.93 |
| `before_round_data_depolarization` | 2.61 | 0.90 | 1.12-1.13 | 0.59 |
| `after_clifford_depolarization` | 1.37 | 0.80 | 1.12-1.14 | 0.68 |

Share of 100 trials assigned to the parameter that was actually raised, over the six circuits:

| raised parameter | d = 5, p = 0.3 % / 0.6 % | d = 7 | d = 9 |
| --- | --- | --- | --- |
| `before_measure_flip_probability` | 96 % / 100 % | 100 % / 100 % | 100 % / 100 % |
| `after_reset_flip_probability` | 91 % / 96 % | 100 % / 100 % | 100 % / 100 % |
| `before_round_data_depolarization` | 72 % / 95 % | 90 % / 99 % | 95 % / 99 % |
| `after_clifford_depolarization` | 51 % / 70 % | 70 % / 87 % | 80 % / 86 % |
| none (nominal, called nominal) | 56 % / 69 % | 62 % / 76 % | 74 % / 87 % |

- The three parameters that act at one point of a round have a signature in the profile: a reset flip lifts the first
  round, where the detector sees its own reset, from 0.84 to 1.03; a measurement flip lifts the final round, built
  from the data-qubit measurements, from 0.69 to 0.93; a data depolarization before each round lifts the middle
  rounds and so pushes the final round down to 0.59.
- The gate noise is the hardest, and it is the one a profile can least distinguish from the circuit simply being
  noisier everywhere: it already dominates the nominal rate, so raising it by 1.37 nearly rescales the whole profile.
  Its share is 51-87 %, most of the rest being called nominal.
- The classification is meant for a sample where a change has already been established, by the total or otherwise.
  Run on the nominal circuit it still names a parameter in 13-44 % of trials, because it only compares five
  candidates and has no threshold of its own.
- Both the candidate profiles and the calibration are sampled here, 20,000 and 5,000 shots. Under the nominal error
  model each profile can be computed exactly instead, which would remove this part of the noise and the bisection
  with it.

## Exact rates instead of a sample

Every comparison above measures deployment shots against 20,000 nominal shots, so the reference carries its own
sampling noise, which is of the size of the smallest faults these tests are meant to catch. Under the error model
the nominal rates are not statistics at all. For independent error mechanisms, each flipping a set of detectors with
probability p_e, a detector fires with probability (1 - Π(1 - 2p_e))/2 over the mechanisms that flip it, and the
pairs and the expected total follow the same way. [tools/dem_export.py](../tools/dem_export.py) writes a memory's
model as Stim's flattened text, and PQCF reads it and computes those probabilities in exact rationals:

```sh
for d in 5 7 9; do for p in 0.003 0.006; do
  docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -v "$PWD":/repo:ro -v "$PWD/out":/out \
    -w /repo qcs-tools python tools/dem_export.py /out $d $p
done; done
diff site/data/surface_d5_p006.dem out/surface_d5_p006.dem
# PQCF, branch qec/detector-rates (pq_qec, pq_lean:detector_rate/2); examples/lean/REPRODUCE.md there has the images
git clone -b qec/detector-rates https://github.com/quanterall/pqcf.git ../pqcf
cp out/*.dem ../pqcf/examples/lean/data/
(cd ../pqcf && LEAN_CHECK_SRC=../erlang-lean4 DEMO=detector_rates sh examples/lean/run.sh)
```

The result, [site/data/exact-detector-rates.json](../site/data/exact-detector-rates.json), covers all six memories
this page tests - every detector's firing probability, the expected detection events per shot and the per-round
sums:

| memory | detectors | mechanisms | detection events per shot, exactly |
| --- | --- | --- | --- |
| d = 5, p = 0.3 % | 120 | 1,677 | 5.135037351 |
| d = 5, p = 0.6 % | 120 | 1,677 | 9.817250651431 |
| d = 7, p = 0.3 % | 336 | 5,471 | 15.499724921197 |
| d = 7, p = 0.6 % | 336 | 5,471 | 29.54137590202 |
| d = 9, p = 0.3 % | 720 | 12,705 | 34.640315580633 |
| d = 9, p = 0.6 % | 720 | 12,705 | 65.908120104044 |

Only the d = 5, p = 0.6 % model is published as text
([site/data/surface_d5_p006.dem](../site/data/surface_d5_p006.dem), 100 kB); the others are regenerated by the
command above, the d = 9 ones being 800 kB each. PQCF reads the probabilities as the decimals the file is written
with, so what it computes belongs to exactly that model, and it writes the arithmetic as Lean 4 statements that
lean-check checks: valid for a detector with 3 mechanisms, for the one with 80, and for the total of all 120 rates
of the published model, while a rate altered by 1e-9 is invalid.

Nothing in those numbers was sampled, so [tools/exact_rates_check.py](../tools/exact_rates_check.py) compares them
with 200,000 Stim shots of each circuit
([site/data/exact-rates-check.json](../site/data/exact-rates-check.json)):

```sh
docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -v "$PWD":/repo:ro -v "$PWD/out":/out \
  -w /repo qcs-tools python tools/exact_rates_check.py /out
diff site/data/exact-rates-check.json out/exact-rates-check.json
```

- Per detector, the largest standardised difference is 2.4 to 4.1 by model, over 120 to 720 detectors, where the
  expected maximum of that many standard normals is 2.9 to 3.4; at most 0.4 % of the detectors of a model are beyond
  three standard deviations.
- The total's error bar is taken from the per-shot totals, not from the detectors separately: they share error
  mechanisms, so an independent variance understates it by about a third (0.0067 against 0.0099 at d = 5,
  p = 0.6 %). Against that bar the six totals sit between −2.7 and +0.6 standard deviations. The sharpest of them,
  −2.7 at d = 5, p = 0.6 %, is the sample and not a bias: over the seeds 3, 7, 11, 23 and 101 the same comparison
  gives +0.57, +0.14, −0.07, −2.69 and −1.06.
- What it buys the tests above: a reference with no sampling noise, which matters where they are weakest, at a
  readout change of about 1.25 p; and the variance of the total, which the pair probabilities give in the same
  arithmetic, so a threshold can come from the model rather than from 100 nominal samples.
- What it does not cover: that the circuit's noise is this set of mechanisms with these probabilities is Stim's
  statement. The certificate covers the step from the mechanism list to the rate.

## Which knob moved, from exact profiles

"Which knob moved" takes two things from samples: each raised parameter's factor, by bisection on 5,000-shot samples,
and the five candidate profiles, from 20,000-shot samples. Both now come from the model.
[tools/profile_models.py](../tools/profile_models.py) bisects each factor on the model's own expected total,
Σ (1 - Π(1 - 2p_e))/2 from Stim's detector error model, to 1e-9, and writes the model at each calibrated factor
([site/data/profile-factors.json](../site/data/profile-factors.json)); PQCF computes each model's per-round sums
exactly (`examples/lean/detector_rates.erl`), and [tools/exact_profiles.py](../tools/exact_profiles.py) gathers them
into [site/data/exact-profiles.json](../site/data/exact-profiles.json).
[tools/round_profile_exact.py](../tools/round_profile_exact.py) then runs the published classification unchanged
- the same chi-square, the same 100 trials of 512 shots - so the comparison isolates what removing the sampling does
([site/data/round-profile-exact.json](../site/data/round-profile-exact.json)):

```sh
docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -v "$PWD":/repo:ro -v "$PWD/out":/out \
  -w /repo qcs-tools python tools/profile_models.py /out
diff site/data/profile-factors.json out/profile-factors.json
# PQCF, on each out/profile_*.dem: examples/lean/detector_rates.erl, then
docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -v "$PWD":/repo -w /repo qcs-tools \
  python tools/exact_profiles.py out/profile-factors.json PQCF_OUTPUT_DIR site/data/exact-profiles.json
docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -v "$PWD":/repo:ro -v "$PWD/out":/out \
  -w /repo qcs-tools python tools/round_profile_exact.py /out
diff site/data/round-profile-exact.json out/round-profile-exact.json
```

- **The published calibration was off where the model is small.** The factors from 5,000-shot samples miss the
  model's by up to 8.1 % at d = 5, p = 0.3 % (the measurement flips: 2.26 against 2.46), 1.8 to 5.7 % at d = 5,
  p = 0.6 %, and under 3.4 % beyond; at d = 7, p = 0.6 % and at d = 9 they agree within 0.6 %. Fewer detectors make a
  noisier sampled total, and the bisection, run against one seed throughout, settles on that noise.
- **The bulk rounds are exactly alike.** In every exact profile the middle rounds are equal to the last digit (1.116
  four times over at d = 5, p = 0.6 %, nominal), where the sampled profiles above spread from 1.11 to 1.12: the
  spread was sampling noise, and the model is uniform in time away from its two ends.
- **The classification hardly changes.** Share of 100 trials called right, exact profiles against the published:

  | memory | gate noise | data depolarization | measurement flip | reset flip | none (nominal) |
  | --- | --- | --- | --- | --- | --- |
  | d = 5, p = 0.3 % | 62 / 51 % | 78 / 72 % | 97 / 96 % | 95 / 91 % | 57 / 56 % |
  | d = 5, p = 0.6 % | 75 / 70 % | 94 / 95 % | 100 / 100 % | 98 / 96 % | 69 / 69 % |
  | d = 7, p = 0.3 % | 69 / 70 % | 95 / 90 % | 100 / 100 % | 100 / 100 % | 73 / 62 % |
  | d = 7, p = 0.6 % | 76 / 87 % | 98 / 99 % | 100 / 100 % | 100 / 100 % | 78 / 76 % |
  | d = 9, p = 0.3 % | 83 / 80 % | 96 / 95 % | 100 / 100 % | 100 / 100 % | 78 / 74 % |
  | d = 9, p = 0.6 % | 90 / 86 % | 100 / 99 % | 100 / 100 % | 100 / 100 % | 82 / 87 % |

  A share of 100 trials carries about five points of sampling error, and the 30 pairs agree within it but for a few
  of up to 11 points, in both directions, as many as chance gives. The conclusions of "Which knob moved" stand as
  published: the three parameters that act at one point of a round are named reliably, the gate noise least, and on
  the nominal circuit the rule still names a parameter in 18 to 43 % of trials. What changed is that the scenario is
  now exactly the one the section describes, a 20 % rise in the total, and that its candidates carry no noise.
- What this leaves sampled is the classification itself, and its statistic: the chi-square treats each round's
  detectors as independent binomials, where the exact per-round variances of "Thresholds from the model" would
  account for their correlation. That is the next refinement, and a separate one.

## Thresholds from the model

The deployment tests above take two things from samples: the reference, from 20,000 nominal shots, and each 1 %
threshold, from the 99th percentile of 100 nominal samples. Both can come from the error model instead. PQCF computes
the exact mean and variance of the per-shot total and of the first-minus-final-round contrast for each memory
(`pq_qec:linear_variance/2`, branch `qec/exact-variance`; [site/data/exact-moments.json](../site/data/exact-moments.json)).
Two detectors that share no error mechanism are exactly uncorrelated, so only the pairs inside some mechanism count:
782 at d = 5, 6,238 of the 258,840 at d = 9. The standard error of a 512-shot mean is then known exactly, and each
threshold is the normal quantile of it: 2.326 standard errors for the total (one-sided), 2.576 for the contrast
(two-sided). The normal shape is the one approximation, for a mean of 512 shots; the mean and the variance are exact.

```sh
docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -v "$PWD":/repo:ro -v "$PWD/out":/out \
  -w /repo qcs-tools python tools/model_thresholds.py /out
diff site/data/model-thresholds.json out/model-thresholds.json
```

[tools/model_thresholds.py](../tools/model_thresholds.py) measures what those thresholds do, and what the published
procedure does, for each of the six memories
([site/data/model-thresholds.json](../site/data/model-thresholds.json)):

| false-alarm rate, target 1 % | from the model, 2,000 fresh nominal samples | the published procedure, 10 replications × 1,000 |
| --- | --- | --- |
| d = 5, p = 0.3 % / 0.6 % | total 1.35 % / 1.35 %, contrast 0.65 % / 0.80 % | total 2.6 % / 2.5 % |
| d = 7, p = 0.3 % / 0.6 % | total 1.00 % / 1.10 %, contrast 1.35 % / 0.60 % | total 2.0 % / 1.8 % |
| d = 9, p = 0.3 % / 0.6 % | total 1.00 % / 1.30 %, contrast 0.85 % / 0.75 % | total 2.9 % / 2.4 % |

- **The model's thresholds are calibrated.** All twelve rates lie within two standard errors of 1 % (0.56 to 1.44 %
  for 2,000 samples). Pooled over the six memories the total sits at 1.18 % and the contrast at 0.83 %, each about two
  standard errors off in opposite directions: the total, a sum of counts, has a slightly heavier upper tail than the
  normal, and a two-sided threshold on the contrast loses a little where it is skewed.
- **The published procedure is not.** Its thresholds fire on 1.8 to 2.9 % of fresh nominal samples on average, and a
  single draw of the reference and the 100 calibration samples gives anything from 0 to 8.7 %. A 99th percentile of
  100 values is little more than their largest one.
- **So the detection rates published above are higher than calibrated ones would be**, and it shows where the tests
  are weakest. At a readout increase of 1.25 p the model's thresholds catch it in 49 % of trials at d = 7, p = 0.6 %
  against the published 71 %, and in 64 % against 79 % at d = 9, p = 0.3 %; at 1.5 p and above, and for the reversed
  order, the two agree within a few points. The conclusions of the sections above stand — the total separates a
  relabeling from a readout change, and 512 shots cannot resolve 1.25 p reliably — but that limit is a little lower
  than they state, at the false-alarm rate they state.
- The reversed order still leaves the total at its nominal value: the model's total test fires on it in at most 1 %
  of trials, as it should for a statistic the reversal cannot change.

## Tested

From the repository on 15 November 2026, aarch64 (Cortex-X925 and Cortex-A725), with the images above: all 21 rows
equal to the published ones in every column but the two timings; the chart and the exact tests identical; steps 1 and 2 in 4.5 and 2
minutes. The detector-order check added on 8 December 2026 and the relabeling-against-readout, per-round-profile and exact-rate checks on 24 December 2026, and the thresholds from the model and the exact profiles the same day, all run in the same tools image (the exact rates and moments themselves in PQCF).
