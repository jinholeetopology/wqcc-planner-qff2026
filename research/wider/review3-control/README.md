# Matched-record control and direct-execution comparison

Run `python analyze.py` in the project environment from this directory. The script reconstructs each archived circuit's joint magnetization law and assigns the original stream counts to their corresponding logical wires. It verifies the new mean and joint variance against the stored results. All services retain 12,000 shots. Non-executable cuts take the shared direct fallback.

[English section](section.tex) · [Circuit-level contrasts](results.json) · [Mean risk, cut thresholds and win counts](summary.json) · [Saved-record randomization](record-check.json) · [Analysis](analyze.py)

The fixed-record control reuses archived Aer histograms. It uniformly permutes bitstrings into fixed-size groups using a reproducible independent seed and computes a one-wire-per-record magnetization in addition to the full estimator. For the same replay cases, the observed separate-setting estimate is taken from its original physical arm. An exhaustive four-record permutation check verifies the finite-population variance identity. Pointwise paired intervals in the JSON describe the archived panel and do not adjust for multiple exploratory contrasts.

## Serve a native modular circuit at 12,000 shots

From the project root run the following command in the existing environment.

```sh
.venv/bin/python research/wider/review3-control/serve.py --width 6 --seed 395108635
```

[Serving entry point](serve.py) constructs the requested native modular circuit, graph-matches its candidate cut and samples the local noisy Aer backend. The default on a feasible cut is joint magnetization with zero pilot shots. An infeasible cut falls back to a shared full-width direct run. In a feasible run each secondary shot measures all qubits, and only the fragment records contribute to the endpoint estimate. Optional `--output results.json` writes the class counts and raw full-width histogram. Optional `--sample-seed` changes the sampled realization at fixed circuit.

| Example | Action | Endpoint fragment shots | All-Z shots | Captured output |
| --- | --- | ---: | ---: | --- |
| 6 qubits, seed 395108635 | Joint cut | 10,775 | 1,225 | [6-qubit estimate and counts](serve-demo-6.json) |
| 8 qubits, seed 1925621343 | Joint cut | 10,040 | 1,960 | [8-qubit estimate and counts](serve-demo-8.json) |
| 8 qubits, seed 709047799 | Shared direct | 0 | 12,000 | [8-qubit fallback and counts](serve-demo-8-fallback.json) |

An optional combined policy uses 75% of the original magnetization allocation at six qubits and 62.5% at eight, with integer rounding and the released shots distributed proportionately across endpoint classes. The direct endpoint contribution is 8% at six and zero at eight. Run `python serve.py --width 6 --seed 395108635 --policy combined` for a 12,000-shot example. The default `joint` policy keeps the original ledger. [Three paired serving regression checks](combined-serving-check.json) include both feasible widths and an eight-qubit direct fallback. Reproduce them with `python check_refinements.py`.
