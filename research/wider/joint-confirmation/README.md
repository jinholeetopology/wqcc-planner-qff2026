# Independent confirmation of joint magnetization readout

Section 8.8 of the [English manuscript](../../fixed-budget-wqcc-expanded.pdf) uses new draws of the original WQCC modular circuit generator. The study has three primary comparisons. Both widths compare a graph-matched cut with a shared magnetization setting against the same cut with separate single-wire settings. At six qubits a paid threshold rule competes against the shared-setting policy without a pilot.

The 256-shot pilot is eligible on a feasible six-qubit cut with at most seven compiled direct CXs. At most 162 positive endpoint parities trigger a return to direct execution. Both branches use 11,744 additional shots. All other executions spend the full 12,000 on the main estimates. Infeasible cuts stay in every policy mean as shared direct runs.

Across all seeds, joint readout reduced mean two-target MSE by 3.97% at six qubits and 0.94% at eight. At six qubits the frozen paid rule changed MSE from 0.0039884 to 0.0039793. Its paired family-adjusted interval included zero.

| Evidence | Files |
| --- | --- |
| Development, frozen policy and 1,280 fresh circuit seeds | [Threshold selection and sampling](freeze.py) · [Frozen design and training hashes](design.json) · [Circuit and threshold audit](check_design.py) · [Gate-list overlap check](design-check.json) |
| Expected finite-shot comparison | [Planner and evaluator](evaluate.py) · [Per-circuit risks, integer ledgers and pilot counts](holdout.json) |
| Mean differences, uncertainty and proof checks | [Paired analysis](analyze.py) · [Numerical results](summary.json) · [Lean identities](JointReadout.lean) |
| Independent sampled execution | [Aer replay](replay.py) · [Sufficient counts and estimates](replay.json) · [Reconstruction audit](check_replay.py) · [Audit results](replay-check.json) |

Run in the existing project environment from this directory. Worker count affects execution time. The design hash is checked against both training data and the inherited evaluators. Each replay checks a physical shot ledger. Statistical uncertainty in the primary estimates is over circuit seeds. Integration of the binomial pilot and finite-shot main estimator removes repeat-sampling noise from those estimates.

```sh
python freeze.py
python check_design.py
python evaluate.py --workers 8
python analyze.py
python replay.py
python check_replay.py
lean +leanprover/lean4:v4.36.0 JointReadout.lean
```
