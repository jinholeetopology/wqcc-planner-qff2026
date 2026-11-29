# Alternative uses of the 12,000-shot budget

The two extensions compare an integer reallocation after adopting joint readout and a 64/256-shot pilot with an early exit. Each uses the original unblended endpoint estimator. Reallocation and early exit are evaluated as separate changes. The frozen training panel has 256 old native seeds per width. The prospective extension panel draws 64 new native seeds per width, distinct from the blend confirmation. Each arm spends 12,000 shots across both observables per serving run. The risk calculation integrates over those shots under the stationary simulator. IQM time-block data are outside this panel.

| Evidence | File |
| --- | --- |
| Development fits, thresholds, random seed law, test cases, three contrasts | [Design](design.json) · [Freeze script](design.py) |
| Exact integer fragment covariances, stopping paths and circuit-level outcomes | [Evaluator](experiment.py) · [Fresh results](results.json) |
| Retrospective check of the same stopping rule on Section 8.8 | [Analysis](archive_check.py) · [Archived replay](archived-stopping.json) |
| Arithmetic, budget and independent two-stage path checks | [Verification](audit.py) · [Audit results](audit.json) |

Within the project environment, run the following from this directory.

```sh
python design.py
python experiment.py
python archive_check.py
python audit.py
```
