# Reviewer follow-up at 12,000 shots

The two targets are logical endpoint parity and mean magnetization. Risk is the average of their two mean squared errors. Each policy has 12,000 physical shots in total. Reported risks integrate finite-shot sampling under the declared synthetic channel. Sampled Aer records check the implementation and shot ledgers.

| Question | Evidence | Finding |
| --- | --- | --- |
| Does measuring the magnetization jointly help at the same cut? | 1,024 archived six-qubit and 256 archived eight-qubit circuits | Average risk fell by 3.97% and 0.94%. In the 118 feasible eight-qubit cases it fell by 3.53%. |
| Does the joint cut policy beat shared direct execution? | The same circuits, with direct fallback on infeasibility | Average risk fell by 31.92% and 19.50%. |
| What does using all columns of the same record contribute? | Random balanced one-bit assignment to the same full-width records | Reuse accounts for 89.7% and 83.4% of the two grouping gains. Conditional mean-square dominance holds for any fixed set of records. |
| Can those records also improve six-qubit endpoint parity? | Frozen 8% direct parity, 92% fragment estimate, 512 fresh six-qubit circuits | Mean risk fell another 0.385%. The paired 95% interval for the absolute difference was [−27.75, −2.78] in units of 10⁻⁶. |
| Should shots be shifted after grouping? | 64 new circuits per width, width-specific multipliers fixed on older data | Transferring 25% or 37.5% of the inherited magnetization allotment to the endpoint lowered mean risk by 8.54 or 8.25 in units of 10⁻⁶. |
| Should we buy a pilot? | Six-qubit two-look policy, all pilots paid out of 12,000 | Early stopping used 121.93 shots per query on average. It beat the fixed pilot, and the interval for its difference from reallocation without a pilot included zero. |
| Does the result transfer? | Four synthetic channels, the same 12 modular cases per width and 24 fresh one-step spin circuits per width | The modular six-qubit 8% blend reversed at higher noise and in the separate spin panel. Physical calibration blocks are pending. |

## Data and replication

- [One-page results brief](review-brief.pdf) and [editable brief](review-brief.tex).
- [Full English manuscript](../../fixed-budget-wqcc-expanded.pdf) and [self-contained TeX](../../fixed-budget-wqcc-expanded.tex).
- [Cut comparison, thinning proof, target-weight sweep, raw-record audit and serving command](../review3-control/README.md).
- [Fresh parity blend, design, per-circuit risks, raw Aer records and Lean check](../review3-blend/README.md).
- [Shot reallocation and sequential stopping, design, data and independent arithmetic checks](../review3-extensions/README.md). [Combined estimator and all three comparisons](../review3-blend/combined.json).
- [Frozen transfer design](scenario-design.json), [case-level risks and four-scenario summaries](scenarios.json), [model and logical mask implementation](scenarios.py).
- [Pilot sensitivity and sharp break-even radius](drift.json), [calculation](drift.py).

From the project root, run the two cross-family and sensitivity analyses with the benchmark interpreter.

```sh
.venv/bin/python research/wider/review3/drift.py
.venv/bin/python research/wider/review3/scenarios.py
.venv/bin/python research/wider/review3/check_transfer.py
.venv/bin/python research/wider/review3/garnet-layout.py
```

## Physical IQM experiment

[Acquisition and scoring protocol](iqm-protocol.md) · [Frozen run order](iqm-schedule.json) · [Offline scorer](iqm_blocks.py) · [Local configuration and read-only probe](iqm_preflight.py)

For local credentials use the project-root `.env`. Its template is [here](../../../.env.example). The official Resonance URL defaults to `https://resonance.iqm.tech/`. Set `IQM_QUANTUM_COMPUTER` to the service alias for the physical backend and `IQM_RUN_CREDIT_LIMIT` to the intended spending ceiling before acquisition. The configuration and architecture checks submit zero jobs. Install the SDK in a separate environment to preserve the simulation versions.

```sh
.venv-iqm/bin/python research/wider/review3/iqm_preflight.py
.venv-iqm/bin/python research/wider/review3/iqm_preflight.py --connect --backend garnet
```

On 29 November 2026 a metadata-only authenticated query of the physical Garnet backend identified calibration set `e36c2f43-0d96-47a1-b286-e52fcb5d58d1`. It listed 20 qubits, 19 with both native PRX and standard measurement, and 27 CZ connections. The project records zero submitted hardware jobs and zero hardware shots. [Dated architecture snapshot](garnet-architecture.json) · [Six compiled full-width programs and decoded probabilities audit](garnet-layout.json) · [Offline compilation and replay](garnet-layout.py)

The full balanced schedule requires 2,952,000 shots across three distinct calibration sets. IQM describes metered use in QPU seconds. The cost for this schedule requires a backend-specific estimate. The files here contain a prospective schedule and offline analysis. [IQM Resonance pricing](https://iqm.tech/products/iqm-resonance/) · [IQM Client manual](https://docs.iqm.tech/iqm-client/user_guide_qiskit.html)

## Primary sources and reading notes

- Tuziemski et al., *Efficient Reconstruction, Benchmarking and Validation of Cross-Talk Models in Readout Noise in Near-Term Quantum Devices*. [arXiv](https://arxiv.org/abs/2311.10661) · [Paper](https://arxiv.org/pdf/2311.10661) · [English note](reading/2311.10661-note.pdf) · [TeX](reading/2311.10661-note.tex).
- Rudinger et al., *Probing Context-Dependent Errors in Quantum Processors*. [arXiv](https://arxiv.org/abs/1810.05651) · [Paper](https://arxiv.org/pdf/1810.05651) · [English note](reading/1810.05651-note.pdf) · [TeX](reading/1810.05651-note.tex).

The [second review and native shot reconstruction](../garnet-review/README.md) extend the whole-register audit to the fragment and separate settings, quantify bootstrap uncertainty, and supply the matched physical comparison sheet.
