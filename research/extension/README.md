# Fixed-budget circuit cutting experiments

The [expanded manuscript](../fixed-budget-wqcc-expanded.pdf) gives the assumptions, proofs, experiment definitions and numerical results. Its [standalone TeX source](../fixed-budget-wqcc-expanded.tex) includes the reproduction commands in Section 9. All hardware profiles here are synthetic. A shot is one execution of one physical circuit.

| Research question | Reproduction code | Data and design |
| --- | --- | --- |
| Can signed observable-bias bounds select a cut? | [Pauli selector and holdout](c1_pauli.py) · [Six-qubit transfer](c1_transfer.py) | [Four-qubit design](c1_design.json) · [Four-qubit risks](c1_results.json) · [Six-qubit design](c1_transfer_design.json) · [Six-qubit risks](c1_transfer.json) |
| What changes if physically equivalent records can be reused? | [Exact covariance and class allocation](c2_reuse.py) · [Holdout](c2_transfer.py) · [Aer execution](c2_execute.py) | [Archived comparison](c2-results.json) · [Holdout design](c2-holdout-design.json) · [Holdout results](c2-holdout.json) · [Single-run 12,000-shot ledger](c2-execution.json) |
| Can different masks share a bitstring? | [Matching formula and enumeration](mixed_masks.py) · [Positive covariance expansion](mask_window.py) | [Exact and archived checks](mixed_masks.json) · [Rational matrix coefficients](mask_window.json) |
| How much can a variance bound certify? | [Bound and optimal integer allocation](reuse_bound.py) | [Ledgers, bounds and actual risks](reuse_bound.json) |
| When is a switch to a cut supported by calibration? | [Circuit-level calibration and test](c3_switch.py) | [Design](c3_design.json) · [Circuit-level outcomes and confidence bounds](c3_results.json) |
| How do the rules compare on the same circuits? | [Matched panel](common_test.py) · [Swapped hotspot labels](calibration_swap.py) | [Panel design](common_design.json) · [Matched outcomes](common_results.json) · [Misidentification sensitivity](calibration_swap.json) |
| Which budgets favor the cut? | [Disjoint records](budget_intervals.py) · [Shared records](pooled_window.py) · [Exact Lean witness](BudgetWindow.lean) | [Disjoint risk curves](budget_intervals.json) · [Shared-risk curves and rational checks](pooled_window.json) |

A candidate's population risk integrates its finite-shot sampling noise under the simulator model. Replaying the class allocation in Aer produces a single noisy realization. Per-circuit records retain the infeasible cuts so that their direct fallbacks enter comparisons.
