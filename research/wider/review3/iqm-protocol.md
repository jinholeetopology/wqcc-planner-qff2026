# Prospective IQM calibration-block replication

The [frozen schedule](iqm-schedule.json) spans six circuits, three distinct calibration sets on one backend, and 246 policy executions of 12,000 shots each (2,952,000 total). The order balances each arm's position within each circuit and block. There are four six-qubit circuits and two eight-qubit circuits, including the adverse seed 487008151. The selected cases support a paired, within-circuit test over time. They do not estimate the prevalence of losses in an IQM workload.

## Acquire the records

1. Before acquisition, freeze the backend and per-seed physical layouts and compiled circuit bundles. Save their exact serialized bytes. The layout covers both full-width and fragment mappings. The program bundles identify all gates, physical qubits, classical bits, and logical parity masks. Freeze the separate and joint readout ledgers, deterministic thinning assignment, randomization seed, reconstruction coefficients and data-processing version with the evidence. Externally timestamp or version the manifest.
2. Follow the manifest order, with each run wholly inside its assigned calibration block. Retain provider job IDs, actual start and end times, returned records in shot order and provider calibration identifiers. Record pilot and main shots separately. Each job belongs to one scheduled run. Multiple jobs can implement a single run, including its pilot and selected main branch. Use actual QPU times.
3. D measures both targets on all full-width records. S uses the cut fragments for the endpoint and separate settings for magnetization. J uses those same fragments and a full-width joint magnetization setting, using the inherited ledger for this replication. P uses 256 pilot parity signs on full-width direct and returns to D for at most 162 positives, otherwise to J. P's main ledger has 11,744 fresh records. Use S, J and D at eight qubits and all four at six.
4. On each J run save the reconstructed fragment endpoint, average magnetization from all joint bits, full-width endpoint parity from the same joint bitstrings, and magnetization from a fixed, outcome-independent partition of those bitstrings into the original separate-setting shot counts. Preserve signed fragment streams and per-class counts in the raw archive. These allow an auditor to recalculate the summaries. The scorer constructs the 8% blend only at six qubits. Thinning and blending use the same J job and incur no additional runs.

## Supply the scorer inputs

The frozen-plans JSON object has keys `backend` (nonempty device identifier) and `seeds`. Each key of `seeds` is a scheduled decimal seed as a string. Each value has four keys, `layout`, `full_z`, `fragments`, and `separate_z`. Each role stores an object with `path` relative to the evidence root and lowercase `sha256` of the file bytes. Layout and program identities are per seed and apply across all blocks. Budgets and coefficient ledgers may differ between main branches while the compiled instructions retain their identity.

The records input is a JSON array, one object per scheduled run.

| Fields | Meaning |
| --- | --- |
| `run_id`, `block`, `seed`, `width`, `rep`, `policy` | Copy the identifiers from the frozen acquisition manifest. |
| `backend`, `calibration_set_id`, `job_ids` | Actual backend, provider calibration set, and nonempty array of globally unique provider job-ID strings. |
| `execution_start`, `execution_end` | Timezone-aware ISO 8601 timestamps of the first and last acquisition in the run. Runs have positive duration, strictly increasing starts in manifest order, and nonoverlapping intervals. |
| `raw_path`, `raw_sha256` | One distinct in-root raw file or archive per run. Hash its original bytes. Retain native job responses for every job in the run. |
| `layout_sha256`, `program_sha256` | Per-seed layout digest and a mapping of required component names to their frozen SHA-256 digests. D has `full_z`. S has `fragments` and `separate_z`. J and P have `fragments` and `full_z`. P records both available candidates. |
| `pilot_shots`, `main_shots`, `branch` | Actual integer counts and selected main action. P spends 256 and 11,744. The other arms use 0 and 12,000. For P include integer `pilot_positive`. |
| `endpoint`, `magnetization` | Reconstructed estimates from the selected action's main records. J additionally supplies `full_zz` and `thin_magnetization`. |

All artifact paths are relative to the explicit evidence root and must resolve within it. Retain read-only copies of the schedule, frozen plans, input rows and evidence. Run offline from this directory in the project environment.

```sh
python iqm_blocks.py
python iqm_blocks.py --records runs.json --frozen-plans plans.json \
  --evidence-root iqm-evidence --output block-gaps.json
```

The first command runs the synthetic integrity tests and verifies the existing schedule. The second reads and hashes evidence and frozen artifacts and checks metadata consistency, job uniqueness, chronology, component sharing, declared shot totals and routing. It returns block- and width-specific paired squared-loss differences against the six fixed logical references. Negative values favor the first arm named in the key.

Job identity, layout-to-executed-job correspondence, calibration assignment, actual shots, timestamps, thinning implementation and reconstructed values originate with the operator and provider exports. The scorer hashes opaque provider archives and checks the supplied declarations. It does not query IQM, decode those archives, independently authenticate execution, or independently reconstruct observables. Qualification as hardware evidence requires checking the provider exports, native per-class counts, timestamps, ordered thinning and estimates against the rows. A matching hash provides byte integrity relative to the supplied digest. Independent version history or trusted timestamps establish when the plan was frozen.

## Score the focal readout experiment

Seed 487008151 uses three paired S and J repetitions per calibration, with 10,048 fragment shots and 1,952 magnetization shots per arm. Preserve the entire ordered readout matrix, the logical column names, and each fragment's keyed measurement history. Validate the acquired readout mode and native program against the saved calibration. [Pinned programs and offline replay](../garnet-review/README.md).

Use magnetization MSE as the primary endpoint for this seed and equal-weight two-target MSE as secondary. Display the [same-seed ring references and three measured blocks](../garnet-review/device-comparison.md). Report J minus S for mean magnetization, sampling variance, and squared bias. For each joint run record both one independently randomized thinning and the exact conditional saving computed from the sample covariance in logical-site order. Conditioning averages over the random thinning assignment and consumes zero shots. [Implementation](../garnet-review/followup.py).

For the focal magnetization contrast use the simultaneous bounds in the review fixture's compare.py. It forms exact binomial marginal intervals for the separate site probabilities and joint Hamming-weight categories, with a Bonferroni correction over the three blocks and 2w+1 marginals per block. Propagate the bounds through squared bias and variance at the original arm budgets. Three intervals strictly below zero support persistent joint superiority; three strictly above support separate superiority. Opposite significant signs across blocks indicate reversal. Other outcomes leave the ordering unresolved. These bounds assume independent stationary shots within each block. The quota covers the focal magnetization test; the other estimates are descriptive. Dedicated arms would be needed for early stopping and post-grouping reallocation.
