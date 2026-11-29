# WQCC Planner · Circuit cutting at 12,000 shots

**QuantumGrad WQCC Planner · Beyond track.** For one-layer modular circuits under the reference ring noise model, the default uses joint magnetization without a pilot. At 12,000 shots per policy on IQM Garnet, direct execution achieved the lowest mean two-target MSE on all three tested policy cases. Joint readout lowered magnetization MSE on both readout transfer cases. The four Garnet stages used **199,736 physical shots and 77.00 credits** at one calibration.

[One-page English report](research/wider/review3/review-brief.pdf) · [Report TeX](research/wider/review3/review-brief.tex) · [Simulator research manuscript](research/fixed-budget-wqcc-expanded.pdf) · [Manuscript TeX](research/fixed-budget-wqcc-expanded.tex) · [Simulator data and replay](research/wider/garnet-review/README.md)

## What changes the accuracy?

The planner uses a graph cut with joint magnetization when the cut is feasible. Otherwise it estimates both targets directly from the same full-width bitstrings.

| Mean MSE reduction on the independent modular archive | 6 qubits (1,024 circuits) | 8 qubits (256 circuits) |
| --- | ---: | ---: |
| Separate to joint magnetization at the same cut | 3.97% | 0.94% |
| Shared direct execution to the no-pilot joint policy | 31.92% | 19.50% |

A fixed 8% contribution from direct endpoint parity lowered MSE by another 0.385% on 512 fresh six-qubit circuits with the original joint allocation. A separate experiment supported shifting some magnetization shots back to the fragments at both widths. The optional combined policy implements both changes. Its incremental gain over either individual change remains uncertain. On the six-qubit stress panel, direct execution won at lower noise. At higher noise cutting won and separate readout beat joint readout on that cut. [Experiments and prospective IQM protocol](research/wider/review3/README.md)

After [setting up the project environment](#reproduce), replay one seeded 12,000-shot run.

```sh
.venv/bin/python research/wider/review3-control/serve.py --width 6 --seed 395108635
```

## Hardware results on IQM Garnet

All four stages ran on calibration `e36c2f43-0d96-47a1-b286-e52fcb5d58d1` with frozen layouts and measurement allocations. Each full policy used 12,000 shots per repetition. Its loss gives equal weight to the squared errors of endpoint $ZZ$ and mean magnetization against the ideal circuit. The physical ledger counts shared records once.

| Stage | Physical shots | Actual credits |
| --- | ---: | ---: |
| A. Signed intermediate measurement and basis-state controls | 5,120 | 2.50 |
| B. Three eight-qubit policy comparisons | 77,856 | 36.00 |
| C. Six pairs of magnetization readout measurements | 20,760 | 6.50 |
| D. Four six-qubit policy comparisons | 96,000 | 32.00 |
| **Stages A–D** | **199,736** | **77.00** |

**A. Intermediate measurement.** For seed `534553903`, fragment stream 91, two decoders agreed on every signed shot. The first and last readings of `QB3` differed on 34 of 1,024 shots. The first- and last-read signed means were 0.671875 and 0.667969, respectively. Joint and separate basis-state controls accounted for the remaining 4,096 shots.

**B and D. Full policies.** MSE is the observed average in units of $10^{-6}$. Stage B uses the same endpoint fragment records for both cut policies. In Stage D, the blend uses 92% fragment $ZZ$ and 8% direct parity from the cut policy's existing joint magnetization records. It incurs zero additional shots or credits.

| Seed | Repetitions | Direct MSE | Cut + separate MSE | Cut + joint MSE | Cut + joint, 8% blend MSE | Actual credits |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `487008151` (8 qubits) | 3 | **565.23** | 695.84 | 707.33 | — | 36.00 |
| `801820219` (6 qubits) | 2 | **112.43** | — | 1,032.71 | 839.26 | 12.00 |
| `534553903` (6 qubits) | 2 | **1,253.38** | — | 1,924.29 | 1,566.95 | 20.00 |

Both eight-qubit cut policies beat direct in two of three repetitions. The larger endpoint error in the first repetition gave direct the lowest mean. On the six-qubit seeds, the blend reduced joint-cut MSE by 18.7% and 18.6%, respectively. Stage B charged 6.00 credits for direct, 26.50 for shared fragments, 2.00 for separate readout and 1.50 for joint readout. Stage D charged 4.00 credits for direct on each seed and 8.00 and 16.00 credits for the respective joint cuts.

**C. Magnetization readout transfer.** Each arm used 1,500 shots at six qubits and 1,960 at eight qubits. Each seed has three pairs. MSE covers magnetization alone and is in units of $10^{-6}$.

| Seed | Separate mean | Joint mean | Mean shift (joint − separate) | Separate MSE | Joint MSE | Actual credits |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `801820219` (6 qubits) | 0.657333 | 0.655778 | −0.001556 | 396.86 | **323.13** | 3.00 |
| `1925621343` (8 qubits) | 0.740816 | 0.737925 | −0.002891 | 96.50 | **17.69** | 3.50 |

The hardware losses describe selected seeds and a single calibration. The simulator averages cover independently generated circuits under the reference ring noise profile.

### Earlier magnetization-only runs

We ran seed `487008151` with identical preparation gates, physical qubit placement, and calibration in both runs. Each run uses 11,712 physical shots over three paired repetitions. Each arm of a pair uses 1,952 shots. Separate readout allocates 244 shots to each of eight single-site circuits, and joint readout records all eight sites on the same shots.

| Garnet acquisition | Separate MSE | Joint MSE | Joint minus separate | Actual credits |
| --- | ---: | ---: | ---: | ---: |
| First run | 234.02 | 151.87 | −82.15 | 3.50 |
| Same-calibration repeat | 190.13 | 115.70 | −74.43 | 3.00 |

MSE entries are in units of 10⁻⁶ for mean magnetization. Joint readout lowered the mean observed loss in both runs and won one of three pairs in each. Both simultaneous 95% intervals included zero. These earlier runs add 23,424 physical shots and 6.50 credits, bringing the recorded Garnet total to **223,160 shots and 83.50 credits**.

## Completed official workbooks

1. [Cut a gate and reconstruct a correlation](01_cut_and_reconstruct.ipynb). Eight exercises cover signed reconstruction, local measurements, total shots, uncertainty and an empirical comparison. The 12 width-four requests spent 144,000 simulated shots. Over four repeats the RMSE was 0.00311 for direct, 0.01314 for equal-allocation cutting and 0.02605 for coefficient-allocation cutting.
2. [Share one budget across observables](02_workloads_and_shared_budget.ipynb). Seven exercises include a new seeded ring, a zero-shot constant target and an executed budget comparison. Doubling the shared budget lowered RMSE in three of four method/target combinations. Direct execution's mean-Z RMSE rose from 0.02269 to 0.02831 across three repeats.
3. [Improve and evaluate the planner](03_improve_and_evaluate.ipynb). Eight exercises implement the workbook proxy, check empty pools and ties, compare against the original direct-first rule through the participant entry point, and report coverage on the public development suite. The independent validation of the new physical-edge rule is below.

## Comparison design

The original connection-specific CX rule raised six-qubit validation error by 25.8% over the official starter, driven by one modular circuit. Replacing individual connection rates with the topology-wide mean gave the same decisions on all 52 targets in that study.

The official planner constructs direct, automatic-cut and structured-cut candidates for each observable. It then allocates measurements across the two selected plans. The experimental change affects candidate ranking. Candidate generation, width limits, compilation, signed reconstruction and the final coefficient-based shot allocator are shared across policies.

The workbook proxy adds a sampling cost, maximum squared quasiprobability coefficient norm divided by the provisional target budget, to a squared two-qubit noise exposure. The workbook uses the nominal two-qubit error parameter times the shot-weighted mean two-qubit gate count. Our rule instead counts each compiled native CX on physical wires `a,b`, weights it by the synthetic Aer parameter `p₂ × [1 + 0.1(a+b)]`, and averages the result using each experiment's provisional shots. A fourth control applies the mean rate over all allowed physical connections to every CX. The scoring formula ranks execution plans and has no fitted parameters. The independent measurements supply its accuracy assessment. [Selector implementation](python/wqcc_planner/participant.py)

The [frozen design](benchmark/results/design.json) records the policy and runner hashes, simulation environment, seeds, limits and evaluation criteria. Each case uses two observables, **12,000 shots total** per policy and repetition, and five paired measurement seeds. Policies receive the same compiled candidate pool. When two policies choose identical plans, the benchmark reuses the same seeded measurement record. It computes ideal answers after selection. The validation uses a fresh seed with the official six-qubit generator, four circuit families, width-constrained and direct-feasible cases, and two product-state controls. The four-qubit sensitivity study holds four circuits fixed and varies each circuit's base CX noise over 0.002, 0.006, 0.012 and 0.024.

## Measured results

| Selection rule | Six-qubit validation, 10 cases | Four-qubit noise sweep, 16 conditions |
|---|---:|---:|
| Official starter, direct first | **0.046173** | **0.028786** |
| Workbook 3, nominal two-qubit error | **0.046173** | 0.030063 |
| Uniform mean over the physical connections | 0.058088 | 0.031254 |
| Error specific to each physical connection | 0.058088 | 0.031254 |

Values are official macro RMSE against the ideal circuit expectation, with equal weight per required stratum. Lower is better. Every rule completed every required case. The 16 conditions in the noise sweep come from four distinct circuits. [Validation case comparisons](benchmark/results/validation/paired-cases.csv) · [Noise-sweep case comparisons](benchmark/results/noise-sweep/paired-cases.csv)

![Validation macro RMSE and shot allocation on the modular case](benchmark/results/validation/comparison.png)

**The modular counterexample.** On the only six-qubit case where the choice changed, the starter measured the endpoint correlation and mean magnetization directly. It needed 7 settings and assigned them 5,995 and 6,005 shots respectively. The edge rule cut three gates for the correlation and kept the magnetization circuit direct. The bundle now needed 654 settings and assigned 11,700 and 300 shots. The primary target's squared coefficient norm reached 147.36. Both target RMSEs increased, taking case RMSE from **0.07305 to 0.12852**. The selector scores each target before the allocator sets the final shared budget. This example shows a cost that the provisional ranking missed. [Exact plans and five paired records](benchmark/results/validation/cases/validation-modular-direct-feasible-0.json)

**Scope.** On the six-qubit set the edge rule tied the workbook proxy in nine cases and lost one. In the four-qubit sweep it tied in fifteen conditions and lost one. Against the direct-first starter in that sweep it won five, tied three and lost eight. For the six-qubit set, single-repeat macro RMSE differences versus the workbook proxy ranged from −0.00439 to +0.02594. Five paired repeats characterize variation on these fixed examples. The local noise model, small circuit family sample and candidate sets limit transfer to other hardware. A next experiment would score the *complete two-observable bundle after shot allocation*, freeze that rule, then compare on fresh circuits with independently varied edge noise. [Verification and shot accounting](benchmark/results/audit.json)

## Finite-budget analysis and follow-up

On the archived modular circuit at 12,000 shots, cutting reduced endpoint bias but increased its sampling variance by a factor of 133. For the original estimator with disjoint fragment records, even the best integer allocation using the model's exact fragment means left the cut with higher expected error. In a separate study of eight new four-qubit circuits under two matched hotspot locations, the joint edge selector reduced population root risk from 0.049316 to 0.045860 relative to the original edge rule. Direct-first achieved 0.041468. The research note gives the variance proofs, budget crossovers and held-out comparisons, together with three open conjectures. [English PDF](research/fixed-budget-wqcc.pdf) · [TeX](research/fixed-budget-wqcc.tex) · [Joint selector](benchmark/joint_selector.py) · [Finite-shot and model results](benchmark/results/followup)

## Observable bias, shared records and calibrated switching

The expanded study tests three ways of choosing or estimating a cut. At 12,000 shots, pooling equivalent physical measurements and reallocating across their classes lowered the archived six-qubit cut's mean squared error to 0.004412, compared with 0.004823 for shared direct measurement. Across four new modular circuits the pooled policy with direct fallback averaged 0.005393 versus 0.005386 for direct. On a separate, matched four-qubit panel, direct, model-based selection and statistically calibrated selection had root risks of 0.045465, 0.037797 and 0.039437 respectively. The study gives exact mixed-mask covariance and budget-window results, with a Lean check for a two-crossing example. [Expanded English PDF](research/fixed-budget-wqcc-expanded.pdf) · [Self-contained TeX](research/fixed-budget-wqcc-expanded.tex) · [Experiment code and data](research/extension) · [Additional papers and English notes](references/extension/README.md)

## Observable-aware planner follow-up

An opt-in planner reduces each Pauli term to its light cone, pools equivalent compiled measurements and reallocates shots from fragment terms that cancel algebraically. The submitted planner and workbook entry points retain their original behavior. The follow-up also tests a rate-based selector on 768 new six- and eight-qubit circuit seeds under three synthetic noise profiles.

In the official bundle simulator, the observable-aware edge planner reached macro RMSE **0.028729, 0.027087 and 0.036995** on the archived validation suite and two fresh draws. The official starter reached **0.046173, 0.039778 and 0.055907** on the same suites. The six-qubit reference-ring comparison between light cones alone and the incumbent joint cut remained inconclusive after multiplicity adjustment. [Opt-in planner, design, simulator data and replay](research/wider/observable-aware/README.md)

## Transfers to six and eight qubits

Section 8 of the research manuscript tests why two feasible six-qubit cuts had opposite finite-shot outcomes and two more failed the recipe cap. Pairing interacting wires cut the mean two-target MSE by 21.8% and 13.7% on two new 24-circuit cohorts, retaining direct fallbacks in the averages. A controlled line experiment isolates the effect of moving a noisy CX from the cut boundary into a module and changing preparation angles. The study includes a separate independently drawn confirmation, finite-shot Aer counts, exact graph eligibility, an observable-based selection certificate and rational Lean checks. [English manuscript](research/fixed-budget-wqcc-expanded.pdf) · [TeX](research/fixed-budget-wqcc-expanded.tex) · [Wider experiments and data](research/wider/README.md)

## Paid pilot selection at six and eight qubits

Section 8.7 traces the 11 six-qubit cut losses to the endpoint and magnetization separately. A frozen 256-shot parity pilot on 256 new circuits per width raised mean MSE by 0.354% at six qubits and 0.016% at eight relative to graph matching. Both paired intervals included zero. The analysis also tests joint magnetization readout under the same budget. [English manuscript](research/fixed-budget-wqcc-expanded.pdf) · [Self-contained TeX](research/fixed-budget-wqcc-expanded.tex) · [Experiments, raw records and Lean checks](research/wider/pilot/README.md)

The independent replication drew 1,024 six-qubit and 256 eight-qubit circuits. Joint magnetization reduced mean MSE by 3.97% and 0.94%, respectively. At six qubits the 162-count direct-return threshold lowered the observed mean by another 0.23%. The family-adjusted interval for the pilot included zero. [Independent replication in Section 8.8](research/wider/joint-confirmation/README.md)

## Reproduce

Run from this folder with Python 3.12. The completed notebooks contain their outputs. To regenerate them, select the project kernel in JupyterLab and restart and run all cells in notebooks 01, 02 and 03 in order. Notebook 3 writes a fresh timestamped development run. The replay below writes its independent benchmark to a new folder.

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r python/requirements.txt
.venv/bin/python python/check_environment.py
.venv/bin/python -m jupyterlab
```

```sh
PYTHONPATH=python .venv/bin/python -m unittest discover -s python/tests
.venv/bin/python benchmark/compare.py --output benchmark/replay
.venv/bin/python benchmark/audit.py --output benchmark/replay
```

The official workbooks and simulator are supplied by UW–Madison WQCC through [QuantumGrad's published materials](https://github.com/quantumgrad/Qiskit-Fall-Fest-2026/blob/e6d8a048e62ee5280077e6a6ab6e9c94c038e691/QFF26-hackathon-prompts/WQCC%20Planner%20Materials.zip). The source ZIP SHA-256 is `9c031bbae350f21bc6bdadc56665e2e150e422a956dff31b9a002469adce3920`. Workbook and benchmark measurements used local Aer. The Garnet section reports physical shots separately.

**AI assistance.** OpenAI Codex proposed the physical-edge hypothesis based on the participant's prior research. At the participant's request, Codex implemented the exercise solutions, selectors, comparison runner and checks, ran the simulations, and drafted the analysis. The benchmark uses the supplied synthetic circuits and profiles. Its plan choices and results come from these executions.
