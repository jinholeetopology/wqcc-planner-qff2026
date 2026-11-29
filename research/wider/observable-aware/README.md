# Looking at the observable before choosing what to run

Three planner changes, tested on 768 new circuit seeds under three synthetic device profiles. All numbers are expected two-target risk (endpoint ZZ and mean Z magnetization) at 12,000 shots per policy, in units of 10⁻⁶. Risk integrates the finite-shot distribution exactly under the synthetic channels, as in the earlier studies of this folder. Nothing here is a hardware result.

| Change | What it does | Code |
| --- | --- | --- |
| Structural folding | A cut subexperiment whose parity reads no measured bit returns +1 on every shot. Substituting that constant cancels monomials, and the streams left without one get no shots. The estimator's value is unchanged on every data set. | [pruning.py](../../../python/wqcc_planner/pruning.py) |
| Light-cone execution | Each Pauli term is propagated backwards gate by gate and the gates it commutes with are dropped. No state is simulated. | [lightcone.py](../../../python/wqcc_planner/lightcone.py) |
| Rate-based selector | Names one complete policy per circuit from four structural features per candidate, the device error rates and eight scale factors fitted offline. | [rate_selector.py](rate_selector.py) |

[observable_aware.py](../../../python/wqcc_planner/observable_aware.py) packages the first two for the official bundle pipeline as an opt-in replacement for `participant.build_plan`. The submitted planner is unchanged.

## Held-out result

The design, seeds, contrasts, predictions and decision rules were fixed in [design.json](design.json) before any policy ran on the new seeds. `held-out-line` was never run during development. The selector scales were fitted on 144 reference-ring development circuits only.

| Policy | ring n=6 | ring n=8 | low-noise n=6 | low-noise n=8 | line n=6 | line n=8 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Always direct | 6,063 | 8,784 | 1,216 | 1,453 | 4,307 | 5,978 |
| Incumbent: pair cut, joint magnetization | 3,933 | 7,492 | 2,017 | 1,528 | 3,787 | 5,250 |
| Same cut, folded | 3,558 | 7,360 | 1,641 | 1,396 | 3,417 | 5,120 |
| Light cones for endpoint and sites | 3,639 | 4,603 | 975 | 981 | 2,975 | 3,395 |
| Folded cut, site light cones | 2,761 | 3,911 | 1,613 | 1,043 | 2,930 | 3,045 |
| Selector, device rates | 2,721 | 3,925 | 983 | 1,010 | 2,678 | 3,045 |
| Selector, stale magnitudes | 3,494 | 3,989 | 1,146 | 1,041 | 2,685 | 3,045 |
| Best candidate in hindsight | 2,558 | 3,867 | 963 | 953 | 2,544 | 3,019 |

512 six-qubit and 256 eight-qubit circuits per profile. The pair cut fits the recipe cap on all six-qubit and 105 eight-qubit circuits, and every policy keeps its declared fallback on the rest. Intervals below are two-sided t intervals at simultaneous 95% over all 60 contrasts.

- **Folding.** Lower than the incumbent on every circuit with a feasible cut and never higher: −375 [−415, −335] at six qubits and −132 [−167, −96] at eight under the reference ring. The frozen rule adopts it.
- **Light cones.** Below always-direct in all six cells, from −242 [−280, −204] to −4,182 [−5,038, −3,325]. The frozen rule adopts it over always-direct.
- **Incumbent.** The folded cut with site light cones is below the incumbent in all six cells. Light cones alone are not: at six qubits under the reference ring the interval is −294 [−596, +8], so that prediction was not confirmed there.
- **Cutting flips sign with the noise level.** The incumbent beats always-direct on the ring and line profiles and loses to it on the low-noise profile (2,017 against 1,216 at six qubits).
- **Selector.** Within 2.9% of the better of the two fixed policies in every cell and 8.6% below it on the held-out line profile at six qubits. The frozen rule keeps it.
- **Calibration.** Holding magnitudes from another profile costs risk where the two profiles disagree about cutting: +773 [531, 1,015] on the ring and +162 [120, 205] on low-noise at six qubits. Replacing every gate location by the device mean changed risk by at most 28 in any cell, with one interval excluding zero (−3.5 [−5.8, −1.2]).

The three profiles share one circuit family and one channel model with rates that grow with the qubit index. The selector's scales, and the finding that gate location carries no information, are specific to that.

## Files and reproduction

| Step | Files |
| --- | --- |
| Development on seeds earlier studies had used | [development-design.json](development-design.json) · [development.json](development.json) |
| Scale fit, fresh seed draw, frozen analysis | [freeze.py](freeze.py) · [design.json](design.json) |
| Planning and exact scoring | [evaluate.py](evaluate.py) · [holdout.json](holdout.json) |
| Contrasts and decisions | [analyze.py](analyze.py) · [summary.json](summary.json) |
| Official bundle pipeline and macro RMSE | [official.py](official.py) · [official/](official) |

Run from this directory in the project environment. `evaluate.py` refuses to run if any hashed source file changed after the design was frozen, and refuses to overwrite a result file.

```sh
PYTHONPATH=../../../python ../../../.venv/bin/python freeze.py
../../../.venv/bin/python evaluate.py --design design.json --output holdout.json --workers 12
../../../.venv/bin/python analyze.py
../../../.venv/bin/python official.py --workers 8
```

## Official bundle pipeline

[official.py](official.py) runs the unmodified `plan_bundle` and `execute_bundle` with five repetitions per case and the sampling seeds of `benchmark/compare.py`. The archived suite reproduces the stored starter and edge scores exactly. The two fresh suites are new draws of the six-qubit validation generator. Each suite has eight family cases and two analytic controls, so a score rests on 40 sampled bundles.

| Planner | Archived validation | Fresh draw A | Fresh draw B |
| --- | ---: | ---: | ---: |
| Starter selection | 0.046173 | 0.039778 | 0.055907 |
| Edge selection (submitted) | 0.058088 | 0.059644 | 0.055907 |
| Starter, pooling and folding only | 0.044208 | 0.037565 | 0.051575 |
| Starter, light cones only | 0.032402 | 0.029077 | 0.037448 |
| Starter, observable-aware | 0.032032 | 0.029927 | 0.037007 |
| Edge, observable-aware | 0.028729 | 0.027087 | 0.036995 |

Qualifying macro RMSE, all required cases complete for every planner. Most of the gain comes from running each Pauli term on its own light cone. Over the 24 non-control cases the observable-aware starter has lower case RMSE than the starter in 23 and higher in 1; these per-case differences come from five repetitions each and carry no interval.
