# What is certified, what is exact, what is sampled

Every result this repository publishes falls into one of four kinds, and the distinction matters more as the share
of proved results grows. This page is the index; each reproduce page has the detail.

- **Certified** — the number is exact and a Lean 4 kernel has checked a statement about it, through
  [lean-check](https://github.com/quanterall/erlang-lean4). The statement is always named, because what is proved is
  narrower than "the result is right": it is the step from the stated inputs to the stated value.
- **Exact** — computed in exact or arbitrary-precision arithmetic by PQCF, with no certificate yet.
- **Sampled** — a seeded Monte Carlo estimate. Reproducible to the bit, and still an estimate.
- **Measured** — a timing or a memory figure, reproducible only in order of magnitude.

## The index

| result | page | kind | what is certified, or why not |
| --- | --- | --- | --- |
| detector rates, totals and round sums of the six memories (`exact-detector-rates.json`) | [noise](../reproduce/noise.md#exact-rates-instead-of-a-sample) | **certified** (d = 5, p = 0.6 %), exact elsewhere | `pq_lean:detector_rate/2` and `detector_total/2`: the rate follows from the mechanism list, and the total from the rates. Not that the mechanism list is the circuit's noise — that is Stim's statement |
| the repetition code's failure probability (`repetition-exact.json`) | [sweeps](../reproduce/sweeps.md#exact-values-and-the-identity-behind-the-two-columns) | **certified** | `pq_lean:repetition_failure/2`: the enumeration over the 2^d error patterns equals the binomial closed form, for every p, at d = 3, 5, 7 and 9 |
| the demos' outcome probabilities (`demo-exact-probabilities.json`) | [demos](../reproduce/demos.md#exact-probabilities) | **certified** (Bell, GHZ, teleportation of a T phase, Grover on three qubits), exact (the published two-qubit Grover, Shor-15) | `pq_lean:qubit_run/3` and `qubit_probability/4`: each amplitude after a gate follows from that gate's matrix entries, and the probability from the amplitudes. Not that the gate matrices are the right ones — a dense reference in `pq_qubit_tests` checks those |
| the binomial p-values of QxStab against Stim (`stim-agreement.json`) | [noise](../reproduce/noise.md#exact-tests) | **exact** | the tail is a sum of binomial coefficients over 2^n, in integer arithmetic. A certificate lists every term, so it is practical to about 256 of them and these tests run at n near 100,000; the useful statement there is the decision p < α, which needs an inequality path in `pq_lean` |
| detector order on 512 shots (`detector-order-check.json`) | [noise](../reproduce/noise.md#detector-order-on-512-shots) | **sampled** | detection shares over 100 trials, at thresholds that aim at 1 % false alarms and give about 2 % |
| relabeling against a readout change (`order-vs-readout.json`) | [noise](../reproduce/noise.md#relabeling-against-a-readout-change) | **sampled**, with an exact invariance | that a relabeling leaves the total and the sorted round sums at their nominal values is exact, and the script verifies it bit for bit; the detection shares are samples |
| which knob moved (`round-profile.json`) | [noise](../reproduce/noise.md#which-knob-moved) | **sampled** | the candidate profiles and the calibration are 20,000- and 5,000-shot samples; superseded by the exact version below |
| which knob moved, from exact profiles (`profile-factors.json`, `exact-profiles.json`, `round-profile-exact.json`) | [noise](../reproduce/noise.md#which-knob-moved-from-exact-profiles) | **exact** profiles and calibration, **sampled** classification | the profiles are PQCF's exact round sums, the factors the model's own expected total bisected to 1e-9; the shares are 100 trials each |
| exact means and variances of the total and the contrast (`exact-moments.json`) | [noise](../reproduce/noise.md#thresholds-from-the-model) | **exact** | `pq_qec:linear_variance/2`; not certified yet, because the statement would list every covariance term — 6,238 at d = 9 |
| thresholds from the model, their false alarms and power (`model-thresholds.json`) | [noise](../reproduce/noise.md#thresholds-from-the-model) | **sampled** (by design), from exact moments | the thresholds come from exact moments with a normal quantile, the one approximation; their false-alarm rate is measured, not assumed, and so is the published procedure's |
| the exact rates against Stim's sampling (`exact-rates-check.json`) | [noise](../reproduce/noise.md#exact-rates-instead-of-a-sample) | **sampled** (by design) | it is the comparison of exact values with 200,000 shots; the error bar for the total comes from the per-shot totals, because the detectors are correlated |
| the demos against their exact probabilities (`demo-exact-check.json`) | [demos](../reproduce/demos.md#exact-probabilities) | **sampled** (by design) | the seeded part is identical from run to run; the demo functions seed nothing, so only their probabilities of zero and one are asserted |
| surface-code logical error per round (`surface-circuit-noise.csv`) | [noise](../reproduce/noise.md) | **sampled** | decoded failures of two samplers, compared by exact binomial tests |
| the repetition sweep's Monte Carlo column (`repetition-sweep.csv`) | [sweeps](../reproduce/sweeps.md) | **sampled** | beside it the same rows are now exact |
| decoder against PyMatching (`decoder-vs-pymatching.json`) | [benchmarks](../reproduce/benchmarks.md) | **sampled** | agreement of two decoders on the same syndromes. Per instance, that a correction matches its syndrome and has the claimed weight is certifiable and not yet done; that it is of minimum weight needs a dual certificate |
| photonic checks: HOM, KLM, fusion, cluster growth, MBQC, loss (`klm-checks.json`, `fusion-checks.json`, `cluster-growth.json`, `mbqc-checks.json`, `loss-checks.json`) | [photonic](../reproduce/photonic.md) | floating point | superseded for the closed forms by the row below; fusion, cluster growth and MBQC remain floating point |
| photonic closed forms: the NS gate's amplitudes and success, CZ, HOM, the detector POVM (`linear-optics-exact.json`) | [photonic](../reproduce/photonic.md#4-the-closed-forms-exactly) | **exact**, theorems written | `pq_lean:radical_identity/5` over ℝ with s⁴ = 2 as hypothesis, by `linear_combination`; not yet run through lean-check |
| one optical mode: squeezing, GKP, cat states (`cv-checks.json`, `gkp-*`, `cv-wigner.json`) | [photonic](../reproduce/photonic.md) | **sampled** and numerical | the moments and overlaps are exact in principle; a Wigner value at a point is transcendental and gets arbitrary precision at best, never a certificate |
| timings, decoder load, memory (`benchmarks.json`, `decoder-load.json`) | [benchmarks](../reproduce/benchmarks.md) | **measured** | not certifiable, and not meant to be |

## What a certificate does not say

Three limits apply to every row marked certified, and they are repeated on each page rather than assumed:

1. **The model is not certified.** That a circuit's noise is a given set of mechanisms with given probabilities
   comes from Stim; that a gate is the matrix we say it is comes from the textbook and our tests.
2. **Soundness, not completeness.** Where a result could be stronger — that a gcd is the greatest, that a matching
   is of minimum weight — only the weaker, checkable statement is made.
3. **A sample is never certified.** Error bars and p-values around a sample can be exact, and some are; the sampled
   value itself cannot be.

The trusted base for the certified rows is Lean's kernel, Mathlib, the pinned toolchain and Lean's three standard
axioms; each verdict lists the axioms its theorems use, and PQCF writes the statements without depending on Lean at
build time ([PQCF's docs/lean-certificates.md](https://github.com/quanterall/pqcf/blob/main/docs/lean-certificates.md)).
