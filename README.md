# WQCC Planner · Circuit cutting at a fixed shot budget

**Qiskit Fall Fest 2026 · Beyond track.** Given a circuit and several observables, choose direct execution or a cut without exceeding the shared shot budget. Our final planner follows each Pauli observable backward through the circuit, removes gates outside its light cone, and uses the existing selection rule on the reduced problem. It pools identical fragment measurements and redirects shots from terms that cancel in the reconstruction.

[Run the final notebook](03_improve_and_evaluate.ipynb) · [One-page report](research/wider/observable-aware/final-brief.pdf) · [Report source](research/wider/observable-aware/final-brief.tex)

## Final planner on the official simulator

| Planner | Archived validation | Fresh draw A | Fresh draw B |
| --- | ---: | ---: | ---: |
| Official starter | 0.046173 | 0.039778 | 0.055907 |
| Original physical-edge selector | 0.058088 | 0.059644 | 0.055907 |
| Observable-aware planner with starter selection | 0.032032 | 0.029927 | 0.037007 |
| **Final observable-aware planner with edge selection** | **0.028729** | **0.027087** | **0.036995** |

Official macro RMSE, 12,000 shared shots per bundle. Each suite contains eight circuit cases and two analytic controls. All planners completed 10 of 10 cases per suite. The final planner lowered macro RMSE by **37.8%, 31.9%, and 33.8%** versus the starter. Most of the improvement came from using observable light cones. [Official evaluation and held-out results](research/wider/observable-aware/README.md)

Across another **768 independently drawn circuit seeds** at six and eight qubits and three synthetic noise profiles, folding reduced expected MSE on every circuit with a feasible cut. The folded cut with light cones for magnetization sites beat the incumbent joint cut in all six width/profile comparisons. Under the reference ring profile alone, switching from separate to joint magnetization at a fixed cut lowered mean MSE by **3.97% at six qubits and 0.94% at eight**. The eight-qubit decrease was 3.53% over the feasible cuts. The no-pilot joint-cut policy with direct fallback lowered MSE versus always-direct by 31.92% and 19.50% in that profile. Low-noise simulations favored direct execution over the original joint cut. [Reference-ring replication](research/wider/joint-confirmation/README.md)

## What transferred to hardware

For the frozen eight-qubit seed `487008151`, both devices used the same logical circuit, observables and shot allocations. Each used its own fixed native layout. The observed loss gives equal weight to squared error in endpoint $ZZ$ and mean magnetization. Lower is better. Values below are in units of $10^{-6}$.

| Device and acquisition | Direct at 12,000 | Cut at 12,000 | Direct at 24,000 | Cut at 24,000 |
| --- | ---: | ---: | ---: | ---: |
| IQM Garnet, original cut, six blocks | **591.58** | 803.81 | **574.83** | 639.89 |
| IBM Yonsei, original cut, six blocks | **778.27** | 1,735.32 | **754.08** | 1,502.93 |
| IQM Garnet, common-shot folded cut, two pairs | **1,064.48** | 1,119.52 | 1,001.98 | **908.25** |

Direct had the lowest average loss for the original cut comparison on both devices. IBM's first block reversed the ordering when its two 12,000-shot records were pooled. The five subsequent blocks did not repeat that reversal, including three fully under the newer IBM calibration. The common-shot Garnet result shows a reversal in one pooled comparison at the original Garnet calibration. Its two 12,000-shot pairs split the wins, and the pooled score shares their shots.

**Folding saves shots and job overhead.** The reconstruction on this circuit is unchanged after removing 18 of 49 fragment settings. Redistributing the 4,877 released endpoint shots lowered the exact MSE conditional on the archived records by 22.47% on Garnet and 10.55% on Yonsei. The live Garnet follow-up acquired its 10,048 endpoint shots in one job containing 64 circuit entries of 157 shots each. A separate 1,952-shot job supplied magnetization. Folded cutting cost **2.75 credits per 12,000-shot policy on average**, compared with **9.21 credits** for the earlier 17-job cut and **2.00 credits** for direct execution in the new comparison. The new experiment used six jobs, 48,000 shots and **9.50 credits**.

**Readout controls.** The original Garnet stages verified the first-read sign in a fragment with repeated measurement, tested joint magnetization on two transfer seeds, and compared 8% and 100% endpoint-parity reuse from the same joint record. The first and last reads disagreed on 34 of 1,024 control shots. The preferability of reusing parity varied by device and circuit. [Notebook hardware analyses](03_improve_and_evaluate.ipynb#10-iqm-garnet-results) · [Hardware aggregates and billing](research/wider/observable-aware/final-hardware.json)

The completed Garnet runs shown in the hardware ledger used **559,160 shots and 229.50 credits**. The six original Yonsei blocks plus the read-order control used **288,256 shots and 446 QPU seconds**. The final observable-aware planner's score comes from the official simulator. Hardware tests isolate specific readout and fragment-allocation changes on fixed circuits.

## Run the submission

From the repository root with Python 3.12:

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r python/requirements.txt
.venv/bin/python python/check_environment.py
.venv/bin/python -m jupyterlab
```

Open [workbook 03](03_improve_and_evaluate.ipynb) and run all cells. The earlier workbooks cover [signed cut reconstruction](01_cut_and_reconstruct.ipynb) and [budget sharing across observables](02_workloads_and_shared_budget.ipynb). The final planner is available as `plan_bundle(instance, "observable_aware")`. Simulator execution and the exported hardware tables require no cloud credentials.

For a command-line check of the final policy on the archived validation suite, run one repetition per case at 12,000 shots and open the generated `report.html`.

```sh
.venv/bin/python python/evaluate_planners.py --manifest benchmark/results/validation/suite/manifest.json --modes observable_aware --replicates 1 --shots 12000 --output benchmark/final-policy-check
```

```sh
PYTHONPATH=python .venv/bin/python -m unittest discover -s python/tests
```

[Official WQCC workbook materials](https://github.com/quantumgrad/Qiskit-Fall-Fest-2026/blob/e6d8a048e62ee5280077e6a6ab6e9c94c038e691/QFF26-hackathon-prompts/WQCC%20Planner%20Materials.zip) · [Research manuscript](research/fixed-budget-wqcc-expanded.pdf) · [Simulator experiment design and data](research/wider/observable-aware/README.md)

**Next experiment.** Interleave direct, light-cone direct and folded-cut acquisition for several fresh circuits across calibration periods. Measure signed endpoint bias and billed usage alongside equal-shot MSE.

**AI assistance** — We used OpenAI Codex for hypothesis development, workbook and planner implementation, experiment code, validation, and writing, and Anthropic Claude for hardware-data auditing, planner improvements, and simulator validation.
