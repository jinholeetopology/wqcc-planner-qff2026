# Garnet comparison after the second review

The [English manuscript](../../fixed-budget-wqcc-expanded.pdf) reports the results in §8.13. The [one-page summary](../review3/review-brief.pdf) gives the decision for one-layer modular circuits in the reference ring noise model. No physical jobs or credits were used.

## Reproduction

Recompute the paired bootstrap and simulator baselines for the six Garnet seeds from the public holdout. Run from the project root with the environment described in the [project README](../../../README.md#reproduce).

```sh
.venv/bin/python research/wider/garnet-review/followup.py
```

[Native checks](native-check.json) cover the six reconstructed endpoints, sign-mask fault controls, 305 fragment probability laws, and 40 single-site circuits with matching preparation gates. [Analysis results](analysis.json) contain the same-seed ring baselines, paired ratio bootstrap, all 66 realized and conditional thinning gains, and the magnetization decomposition for all 18 seed/block pairs. The bootstrap resamples whole circuits within each width, retaining direct fallbacks, with RNG seeds 20261135 and 20261137. The numerator and denominator are summed over the same resampled indices. Intervals describe sampling variability within this generator.

### Replay with the reviewer-supplied fixture

The raw mock replay requires the reviewer-supplied `garnet_mock_shots_and_replay.zip`, available from the reviewer. Its SHA-256 is recorded in [analysis.json](analysis.json). The ideal Born distributions in that archive are fixed across the three mock blocks. Place the ZIP alongside this README to run the native and raw-shot analysis.

```sh
.venv/bin/python research/wider/garnet-review/native_check.py
.venv/bin/python research/wider/garnet-review/followup.py --fixture
```

The archive also contains `reconstruct.py`, `check_returns.py` and `compare.py`. Those scripts reproduced the archived decoded records, cross-checks and focal comparisons. The IQM SDK was used locally to check data types.

## Reading a physical result

Use the [matched comparison sheet](device-comparison.md) and the [acquisition protocol](../review3/iqm-protocol.md). For the primary test on seed 487008151, use the three scheduled S/J pairs within each real calibration. Record the mean shift and variance and squared-bias terms from those same shots. Keep each fixed-seed reference separate from the full generator mean. The full 246-run schedule also includes D and a six-qubit fixed pilot. The 132-run ideal fixture covers the S and J arms.
