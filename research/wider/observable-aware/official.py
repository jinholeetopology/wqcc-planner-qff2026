"""Official bundle pipeline and macro RMSE with the opt-in observable-aware planner.

The archived six-qubit validation suite is rerun with the published sampling
seeds, so the starter and edge rows must reproduce the stored scores. Two
freshly drawn validation suites then test the same six planners on new cases.
"""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch
import json
import os
import sys

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"
os.environ["QISKIT_PARALLEL"] = "FALSE"
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent.parent
sys.path.insert(0, str(ROOT / "python"))

import numpy as np
from qiskit.quantum_info import Statevector
from wqcc_planner import engine, observable_aware, participant, pruning
from wqcc_planner.benchmark import case_description, case_from_spec, load_suite, write_json
from wqcc_planner.bundle import execute_bundle, plan_bundle
from wqcc_planner.engine import InfeasiblePlan, Limits
from wqcc_planner.scoring import summarize
from wqcc_planner.suites import suite_specs

SHOTS, REPEATS, SAMPLING_SEED = 12_000, 5, 917321  # as in benchmark/compare.py
LIMITS = Limits()
ORIGINAL = participant.build_plan
# planner name -> (candidate selector, light-cone reduction, pooling); None means the unmodified planner
MODES = {
    "starter": ("select_starter", None, None),
    "edge": ("select_candidate", None, None),
    "pool_starter": ("select_starter", False, True),
    "cone_starter": ("select_starter", True, False),
    "aware_starter": ("select_starter", True, True),
    "aware_edge": ("select_candidate", True, True),
}
SUITES = [  # (name, index used in the sampling seed, source)
    ("archived-validation", 0, ROOT / "benchmark/results/validation/suite/manifest.json"),
    ("fresh-validation-a", 2, 2026112909),
    ("fresh-validation-b", 3, 2026112910),
]


def cached_candidates():
    """One candidate plan per distinct circuit, observable and strategy, shared by every planner."""
    cache = {}

    def candidate(instance, strategy, allocation, *, limits):
        key = (pruning.signature(instance.circuit, 0), tuple(sorted(instance.observable.to_list(), key=str)),
               instance.max_width, instance.shots, strategy, allocation, limits)
        if key not in cache:
            try:
                cache[key] = engine.plan(instance, strategy, allocation, limits=limits)
            except InfeasiblePlan as error:
                cache[key] = str(error)
        prepared = cache[key]
        if isinstance(prepared, str):
            raise InfeasiblePlan(prepared)
        # Two targets can share a circuit and observable; each still needs a plan under its own ID.
        return replace(prepared, instance_id=instance.instance_id,
                       experiments=[replace(e) for e in prepared.experiments],
                       metadata=deepcopy(prepared.metadata))

    return candidate


def builder(light_cone, pool):
    def build(target, allocation="coefficient", *, limits=None):
        return observable_aware.build_plan(target, allocation, limits=limits, base_builder=ORIGINAL,
                                           light_cone=light_cone, pool=pool)
    return build


def run_case(job):
    suite_index, case_index, source, shots = job
    if isinstance(source, dict):
        case = case_from_spec(source, shots=shots)
    else:
        case = load_suite(Path(source), shots=shots)[case_index]
    instance = case.instance
    plans, failures = {}, {}
    with patch.object(participant, "plan", cached_candidates()):
        for mode, (selector, light_cone, pool) in MODES.items():
            with patch.object(participant, "select_candidate", getattr(participant, selector)):
                build = ORIGINAL if light_cone is None else builder(light_cone, pool)
                with patch.object(participant, "build_plan", build):
                    try:
                        plans[mode] = plan_bundle(instance, "participant", limits=LIMITS)
                    except InfeasiblePlan as error:
                        failures[mode] = str(error)
    # The scoring reference is built only after every plan is final.
    state = Statevector.from_instruction(instance.base.circuit)
    truth = {name: float(state.expectation_value(op).real) for name, op in instance.targets.items()}
    rows, details = [], {}
    for mode, prepared in plans.items():
        summary = prepared.summary()
        details[mode] = dict(choices={n: p.strategy for n, p in prepared.target_plans.items()},
                             experiments=summary["experiments"], physical_shots=summary["physical_shots"],
                             maximum_experiment_width=summary["maximum_experiment_width"],
                             shot_weighted_two_qubit_gates=summary["shot_weighted_two_qubit_gates"])
    for rep in range(REPEATS):
        seed = int(np.random.SeedSequence([SAMPLING_SEED, suite_index, case_index, rep]).generate_state(1)[0])
        for mode in MODES:
            row = dict(case_id=case.case_id, mode=mode, allocation="coefficient", replicate=rep, sampling_seed=seed)
            rows.append(row)
            if mode in failures:
                row.update(status="infeasible", reason=failures[mode])
                continue
            measured = execute_bundle(instance, plans[mode], seed=seed)
            assert measured["qiskit_reconstruction_agrees"] and measured["physical_shots"] <= shots
            targets = {}
            for name, value in measured["targets"].items():
                targets[name] = {k: value[k] for k in (
                    "estimate", "sampling_interval", "sampling_standard_error_approx", "confidence",
                    "physical_shots", "qiskit_reconstruction_agrees")}
                targets[name].update(ideal_reference=truth[name], squared_error=(value["estimate"] - truth[name]) ** 2)
            row.update(status="ok", targets=targets, confidence=measured["confidence"],
                       target_confidence=measured["target_confidence"], physical_shots=measured["physical_shots"],
                       shot_budget=shots, mse=float(np.mean([t["squared_error"] for t in targets.values()])),
                       plan={k: details[mode][k] for k in ("physical_shots", "maximum_experiment_width")})
    return dict(description=case_description(case), rows=rows, plans=details, failures=failures)


def main():
    parser = ArgumentParser()
    parser.add_argument("--output", type=Path, default=HERE / "official")
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    args.output.mkdir(exist_ok=True)
    jobs, layout = [], []
    for name, suite_index, source in SUITES:
        if isinstance(source, int):
            specs = suite_specs("validation", source, "smoke")
            entries = [(suite_index, i, spec, SHOTS) for i, spec in enumerate(specs)]
        else:
            count = len(json.loads(Path(source).read_text())["cases"])
            entries = [(suite_index, i, str(source), SHOTS) for i in range(count)]
        layout.append((name, len(entries)))
        jobs.extend(entries)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        records = []
        for count, record in enumerate(pool.map(run_case, jobs), 1):
            records.append(record)
            print(count, "/", len(jobs), record["description"]["case_id"], flush=True)
    summary, start = {}, 0
    for name, count in layout:
        chunk = records[start:start + count]
        start += count
        document = dict(schema="wqcc-evaluation-v2", modes=list(MODES), allocations=["coefficient"],
                        cases=[r["description"] for r in chunk], replicates=REPEATS, sampling_seed=SAMPLING_SEED,
                        rows=[row for r in chunk for row in r["rows"]])
        write_json(args.output / f"{name}-evaluation.json", document)
        scores = summarize(document)
        write_json(args.output / f"{name}-scores.json", scores)
        summary[name] = dict(
            cases=count,
            macro_rmse={m["mode"]: m["macro_rmse"] for m in scores["methods"]},
            complete_required={m["mode"]: f"{m['complete_required_cases']}/{m['required_cases']}" for m in scores["methods"]},
            case_rmse={m["mode"]: {c["case_id"]: c["rmse"] for c in m["cases"]} for m in scores["methods"]},
            plans={r["description"]["case_id"]: r["plans"] for r in chunk},
            failures={r["description"]["case_id"]: r["failures"] for r in chunk if r["failures"]})
    write_json(args.output / "summary.json", summary)
    for name, block in summary.items():
        print(name, {k: (round(v, 6) if v is not None else None) for k, v in block["macro_rmse"].items()},
              block["complete_required"])


if __name__ == "__main__":
    main()
