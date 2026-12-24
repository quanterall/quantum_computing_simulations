# Reproducing the quantum demos

On quanterall.com ([#demos](https://quanterall.com/#demos)): ten circuits (Bell states, teleportation, Grover, a small
quantum classifier, Shor's algorithm for 15, error-correcting codes and others) simulated live on the Erlang virtual
machine by the service in [quanterall_quantum/](../quanterall_quantum). This page runs the same service on your
machine and checks every endpoint.

## What you need

- Docker, git, curl and bash; about 2 GB of disk for the service's image (Elixir 1.18 and its dependencies, at the
  versions in [mix.lock](../quanterall_quantum/mix.lock)).
- Any Linux or macOS machine.

## Steps

```sh
git clone https://github.com/quanterall/quantum_computing_simulations.git
cd quantum_computing_simulations
git checkout 3c31766
docker build -t quanterall-quantum quanterall_quantum
docker run -d --rm --name qcs-demo -p 127.0.0.1:8080:8080 quanterall-quantum
curl 'http://127.0.0.1:8080/quantum/bell?shots=1000&seed=1'
bash quanterall_quantum/test_all_quantum_demos.sh http://127.0.0.1:8080
docker stop qcs-demo
```

`git checkout 3c31766` **reproduces the published run**: the commit this page was tested at. To **run the latest**
version, leave it out; the results must still be the published ones.

The image builds in about 2 minutes. The service starts in a few seconds (`curl http://127.0.0.1:8080/health` answers
when it is ready).

## What you should see

The `curl` line returns JSON: the counts of the 1,000 shots of a Bell pair (about half `00`, half `11`, never `01` or
`10`) and the circuit in OpenQASM. The same seed gives the same counts every time.

The test script checks every endpoint, its answer's shape and its physics (for example that the Bell pair only gives
`00` and `11`, that Shor's algorithm finds 3 × 5, that each error-correcting code corrects its error):

```
Quanterall Quantum Demo Suite — Integration Test
Target: http://127.0.0.1:8080
────────────────────────────────────────────────

Algorithms, protocols and QML:
  ✓ Bell State
  ✓ Teleportation
  ✓ Grover Search
  ...
Results: 39 passed, 0 failed
```

Run it with **bash**: under `sh` the counts at the end come out as 0.

## How to compare with the published results

- Every check passes: `39 passed, 0 failed`.
- The same request with the same `seed` gives the same counts as quanterall.com's service, for example
  `curl 'https://quanterall.com/quantum/bell?shots=1024&seed=42'` against your
  `curl 'http://127.0.0.1:8080/quantum/bell?shots=1024&seed=42'`. The page's "Reproduce this" box lists more.

## Exact probabilities

The demos' outcome probabilities are mathematics, not measurement, and the page above checks the two engines against
each other. PQCF computes them instead: in exact arithmetic over ℚ(i)[√2], where every entry of these circuits'
gate set lives, with Lean 4 checking both the run gate by gate and the probability that follows from the amplitudes
(branch `qec`-stacked `demos/exact-probabilities`: `pq_qubit`, `pq_lean:qubit_probability/4`, decision record Q3;
`examples/lean/REPRODUCE.md` there has the run and the verdicts).

| demo | outcome | exact probability |
| --- | --- | --- |
| Bell pair | 00, 11 | 1/2 each, and zero for 01 and 10 |
| Grover, two qubits, marking \|11⟩ | 11 | 1, and zero for the rest: one iteration finds it with certainty |
| Shor, N = 15, a = 7 | counting register 000, 010, 001, 011 | 1/4 each, zero for the other four: k ∈ {0, 2, 4, 6}, the period 4, and so 15 = 3 × 5 |

The values are [site/data/demo-exact-probabilities.json](../site/data/demo-exact-probabilities.json), written by
PQCF. [tools/demo_exact_check.py](../tools/demo_exact_check.py) compares them with the NumPy engine:

```sh
docker build -t quanterall-qsim qsim
docker run --rm -u "$(id -u):$(id -g)" -e HOME=/tmp -v "$PWD":/repo:ro -v "$PWD/out":/out \
  -w /repo -e PYTHONPATH=/repo/qsim quanterall-qsim python /repo/tools/demo_exact_check.py /out
diff site/data/demo-exact-check.json out/demo-exact-check.json
```

- A seeded sample of each circuit through the engine, 200,000 shots: the largest standardised difference from the
  exact probability is 1.02 for the Bell pair and 0.99 for Shor's counting register; Grover's outcome is certain, so
  there is nothing to standardise. That part of the file is identical from run to run.
- One call of each demo function, which seeds nothing, for the two claims a sample can refute: an outcome of
  probability zero that appears, or one of probability one that does not. Neither happened.
- The two sides label an outcome differently, and the check says so by failing without the correction: PQCF writes
  the measured qubits in order, the engine prints the register with qubit 0 last. Bell and Grover cannot show it,
  their distributions being symmetric in the two qubits; Shor-15 does, and
  `refuted_without_reversing_the_engine_keys` is true for it alone.
- Not covered: the teleportation demo prepares a random state with free rotation angles, which do not close in
  ℚ(i)[√2]. Its claim — that Bob's qubit reads 0 in every shot, whatever the angles — is a symbolic statement, and
  it stays a sampled result here.

## Tested

From the repository on 15 November 2026, aarch64: the image built in 1 minute 51 seconds, 39 of 39 checks passed in
11 seconds.

The exact probabilities added on 24 December 2026: PQCF on branch `demos/exact-probabilities` with lean-check, and
the comparison in the qsim image, the seeded part reproduced identically.
