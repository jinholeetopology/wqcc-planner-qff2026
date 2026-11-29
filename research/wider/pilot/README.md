# A paid decision about circuit cutting

Section 8.7 of the [English manuscript](../../fixed-budget-wqcc-expanded.pdf) explains the eleven historical six-qubit losses and tests a frozen pilot rule on 256 new native modular circuits per width. The endpoint is the generator's relabeled logical two-qubit parity. A physical run of either policy has 12,000 shots across the endpoint and magnetization. On a queried circuit the paid policy spends 256 on the direct parity and 11,744 on independent estimation. Infeasible circuits stay in the averages.

On the fresh six-qubit panel, full-budget graph matching and the paid rule had mean MSE 0.0040089 and 0.0040231. At eight qubits the corresponding values were 0.0075053 and 0.0075065. Both paired uncertainty intervals included zero. The empirical lower bound at eight qubits exceeded graph matching even after optimizing every count decision. A secondary reanalysis with no pilot and a single shared magnetization readout yielded 0.0038524 and 0.0074396.

| Question | Reproducible evidence |
| --- | --- |
| What distinguished the 11 losses from the 29 wins? | [All 40 historical cases and group summaries](loss-diagnosis.json) · [Development and seed generation](development.py) |
| Does changing just the magnetization measurement help? | [Historical intervention](secondary_readout.py) · [40 circuit-level results](secondary-readout.json) |
| What was fixed before testing? | [Thresholds, seeds, budget, comparisons and statistics](design.json) · [Development grid](development-grid.json) |
| Does the paid rule beat graph matching? | [Planner and evaluator](paid_rule.py) · [All 512 cases, integer ledgers and sampled pilot decisions](holdout.json) · [Paired estimates and uncertainty](summary.json) · [Analysis](summarize.py) |
| Does the result change if magnetization is measured jointly? | [Secondary holdout analysis](grouped_holdout.py) · [All paired results](grouped-holdout.json) |
| How did sampled execution behave? | [Aer measurement records and estimates for both arms](aer-replay.json) · [Cross-checks](audit.py) · [Audit results](audit.json) |
| What can be proved or stress-tested? | [Lean identities](PaidPilot.lean) · [Adverse pilot drift calculation](drift.py) · [Risk envelopes](drift-results.json) · [Optimal finite-panel count decisions](count_ceiling.py) · [Attainable risk bounds](count-ceiling.json) · [Exact-decimal independent sign check](count_certificate.py) · [Certified interval](count-certificate.json) |

Run in the project's Python environment from this directory. The published design and case records are sufficient for reproducing the summaries. To regenerate the data run the following commands in order.

```sh
python development.py
python secondary_readout.py
python paid_rule.py --workers 6
python summarize.py
python drift.py
python grouped_holdout.py
python count_ceiling.py
python count_certificate.py
python paid_rule.py --replay --workers 4
python audit.py
lean +leanprover/lean4:v4.36.0 PaidPilot.lean
```

The primary estimates integrate all possible pilot counts and main-shot outcomes under the stationary workbook noise model. Raw Aer counts provide a distinct execution check. The matched-frequency blind comparator and the drift envelope are analysis controls. The former depends on panel-level selection frequency. The latter allows each circuit's pilot parity probability to shift while holding the main measurement laws fixed.
