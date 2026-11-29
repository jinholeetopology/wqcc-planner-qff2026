# When cutting pays at six and eight qubits

[Section 8 of the English manuscript](../fixed-budget-wqcc-expanded.pdf) · [Standalone LaTeX source](../fixed-budget-wqcc-expanded.tex) · [Statistical sources and English paper notes](reading/README.md)

All main comparisons use 12,000 physical shots **per action across both targets**. The direct control measures both observables on every compatible all-Z bitstring. Population MSE integrates the finite-shot distribution under the specified synthetic channels. Aer replays supply independent sampled checks.

| Question | Design, code and results |
| --- | --- |
| Why did the four earlier six-qubit cases fail to improve on average? How does graph-based pairing compare at larger width? | [Frozen native design](native-design.json) · [Planner and evaluator](native.py) · [Original diagnosis and 48 new case records](native-results.json) · [Sampled Aer runs](native-execution.json) |
| Does the native result repeat on independently drawn cases? | [Independent seed design](native-confirmation-design.json) · [Unchanged policy replay](native_confirmation.py) · [80-case confirmation](native-confirmation.json) |
| Why do some partitions exceed the workbook cap? | [Exact enumeration](native_feasibility.py) · [Eligibility probabilities](native-feasibility.json) |
| How do link placement and preparation affect the result? | [Controlled design](bridge-design.json) · [Circuit construction](bridge_experiment.py) · [120 profile labels](bridge-results.json) · [Crossover calculation](bridge_summary.py) · [Thresholds and stratified results](bridge-summary.json) |
| What happens with actual sampled records or two half-width devices? | [Full Aer replay](bridge_aer.py) · [Counts for 600 paired trials](bridge-aer.json) · [Half-width experiment](bridge_forced.py) · [Allocation comparison and compact-device checks](bridge-forced.json) |
| Can a planner certify an advantage before measurement? | [Policy and caps](selector-design.json) · [Sparse bounds](selector.py) · [Native adapter](native_selector.py) · [Bridge decisions](selector-results.json) · [Native decisions](native-selector-results.json) · [Outcome checks](check_decisions.py) · [Numerical audit](decision-audit.json) |
| Does a frozen switching rule generalize within the controlled family? | [Independent confirmation design](confirmation-design.json) · [Width-specific calibration and scoring](confirmation.py) · [All 800 confirmation profiles](confirmation-results.json) |
| What is provable with an uncertain target, pilots or integer budgets? | [Analytical checks](theory_checks.py) · [Sensitivity and pilot results](theory-results.json) · [Risk and pilot-cost Lean checks](WiderRisk.lean) · [Integer-ledger counterexample in Lean](IntegerWindows.lean) |
| Why did eleven six-qubit cuts lose, and does a charged pilot help on fresh circuits? | [Section 8.7 experiments, proofs, code and raw records](pilot/README.md) |
| Do joint measurements and a conservatively routed six-qubit pilot replicate on new circuits? | [Independent joint-readout study, seed design, results and verification](joint-confirmation/README.md) |

The workbook uses a relabeled interaction graph on a ring. Its matched-pair policy cuts the primary observable and keeps magnetization direct. The controlled family uses a pinned line and removes one central CX for both targets. The two panels answer different experimental questions. Rates in the bridge study are depolarizing strengths, and the model retains its declared readout and single-qubit channels.

The reproduction sequence is in Section 9 of the manuscript. Run Python from the project environment. Each sampled trial assigns a distinct 12,000-shot budget to each arm. Multiple noise maps, two preparation regimes on the same generator seed and sampled repetitions share a seed cluster for circuit generalization.

## Reviewer follow-up

The no-pilot policy, same-bitstring control, fixed parity blend, shot reallocation, workload transfer and IQM calibration design are indexed in the [reviewer follow-up](review3/README.md). The [one-page brief](review3/review-brief.pdf) distinguishes the benefit of cutting from the benefit of joint readout.
