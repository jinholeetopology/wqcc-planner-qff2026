# Fixed endpoint reuse on fresh modular circuits

The primary experiment compares a fragment-only endpoint estimate with an estimate that gives 8% weight to the logical endpoint parity from the existing joint magnetization stream. Both estimators use the same 12,000 shots. The six-qubit weight is frozen from Reviewer 3's report. At eight qubits a frozen zero weight gives an identity check. The operating circuit, layouts, endpoint fragment settings, shot allocation and magnetization estimate are identical within each pair.

On the fresh six-qubit panel, mean MSE fell from 0.0039615 to 0.0039462, a 0.385% reduction. The paired 95% interval for the change was [−27.75, −2.78] in units of 10⁻⁶ MSE. The eight-qubit zero-weight identity held on all 32 control circuits.

* [Frozen protocol and fresh seeds](frozen.json) and [design generator](design.py)
* [Per-circuit finite-shot labels](holdout.json), [mean differences and confidence intervals](summary.json), [evaluator](confirm.py) and [analysis](analyze.py)
* [Gate-list overlap audit](signatures.json) and [audit code](signatures.py)
* [Bitstring and parity counts](records.json) and [replay](records.py)
* [Rational risk identities in Lean](Blend.lean) and [English manuscript section](section.tex)

From the project's Python environment, run the scripts in this directory in the following order.

```sh
python design.py
python signatures.py
python confirm.py --workers 8
python records.py
python analyze.py
python write_section.py
lean +leanprover/lean4:v4.36.0 Blend.lean
```

The primary inference uses conditional finite-shot MSE under the stationary synthetic noise model and independent circuit seeds. The sampled check decodes direct endpoint parity, fragment endpoint and magnetization from physical measurements. Both postprocessors read the same records. Calibration-block drift remains an empirical hardware question.

The [exploratory composition](combined.tex) crosses the frozen parity weight with the frozen reallocation on the existing 64+64 reallocation cohort. [Per-case combined risks and intervals](combined.json) are generated with [exact covariance on both ledgers](combined.py). Run `python combined.py` and `python write_combined.py` to regenerate. The local [serving adapter](../review3-control/serve.py) enables the composed rule with `--policy combined`.
