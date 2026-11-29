"""Matched, predeclared WQCC policy comparison. Run with the project's Python 3.12."""
from __future__ import annotations

import argparse
from copy import deepcopy
import csv
from dataclasses import asdict, replace
import importlib.metadata
import json
import os
from pathlib import Path
import sys
from unittest.mock import patch

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"
os.environ["QISKIT_PARALLEL"] = "FALSE"
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))

import numpy as np
from qiskit.quantum_info import Statevector
from wqcc_planner import participant
from wqcc_planner.benchmark import (
    case_description, case_from_spec, environment, file_hash, load_suite, save_suite, write_json,
)
from wqcc_planner.bundle import execute_bundle, plan_bundle
from wqcc_planner.engine import InfeasiblePlan, Limits, plan
from wqcc_planner.scoring import write_report
from wqcc_planner.suites import suite_specs
from wqcc_planner.visualization import write_plan_artifacts

SHOTS = 12_000
REPEATS = 5
VALIDATION_SEED = 410631
SAMPLING_SEED = 917321
RATES = (0.002, 0.006, 0.012, 0.024)
FAMILIES = ("qaoa", "spin", "variational", "modular")
LIMITS = Limits()
SELECTORS = {
    "starter": "select_starter",
    "workbook_average": "select_average",
    "calibrated_mean": "select_calibrated_mean",
    "edge": "select_candidate",
}


def design():
    files = [Path(__file__), *(ROOT / "python/wqcc_planner").glob("*.py")]
    return dict(
        source_sha256={p.relative_to(ROOT).as_posix(): file_hash(p) for p in sorted(files)},
        environment=environment(), limits=asdict(LIMITS), policies=SELECTORS, shots=SHOTS,
        repeats=REPEATS, sampling_seed=SAMPLING_SEED, validation_seed=VALIDATION_SEED,
        validation="Every case from the official validation/smoke suite; n=6 including controls.",
        diagnostic=dict(families=FAMILIES, seeds=[78311+i for i in range(4)], n_qubits=4,
                        graph="modular", topology="line", relabel=False, base_cx_rates=RATES,
                        one_qubit_error=0.0005, readout_error=0.005, repetitions=REPEATS),
        primary="Eligible official macro RMSE at complete required-case coverage, independently per suite.",
        improvement="Strictly lower qualifying held-out macro RMSE than the comparator; failure to complete a required case precludes an overall win.",
        secondary="Paired case RMSE and common-complete-strata RMSE, descriptive only. The diagnostic sweep varies only the two-qubit noise scale on each of four fixed circuits.",
        sampler="Same measurement seed for all policies in a case/repetition; same ordered selection from the same candidate pool shares its exact simulated measurement record.",
    )


def diagnostic_specs():
    for i, family in enumerate(FAMILIES):
        for rate in RATES:
            yield dict(
                case_id=f"diagnostic-{family}-cx{rate:g}", split="validation",
                stratum=f"{family}/fixed-circuit-cx-sweep", required=True,
                kwargs=dict(family=family, generator_version=2, n_qubits=4,
                            seed=78311+i, max_width=4, layers=1, graph="modular",
                            module_size=2, weighted=True, relabel=False, disorder=0.4,
                            coupling_strength=1.0,
                            hardware=dict(name="line-cx-sweep", topology="line",
                                          one_qubit_error=0.0005, two_qubit_error=rate,
                                          readout_error=0.005)),
            )


def atomic_json(path, data):
    temp = path.with_suffix(".tmp")
    write_json(temp, data)
    temp.replace(path)


def shared_candidate_factory():
    # The official participant entry point requests the three candidates in order.
    # Bundle planning later mutates experiment shot allocations, so detach those
    # records and all metadata. Instructions/terms themselves are never mutated.
    cache = {}

    def candidate(instance, strategy, allocation, *, limits):
        key = (instance.instance_id, strategy, allocation, limits)
        if key not in cache:
            try:
                cache[key] = plan(instance, strategy, allocation, limits=limits)
            except InfeasiblePlan as exc:
                cache[key] = str(exc)
        prepared = cache[key]
        if isinstance(prepared, str):
            raise InfeasiblePlan(prepared)
        return replace(prepared, experiments=[replace(e) for e in prepared.experiments],
                       metadata=deepcopy(prepared.metadata))

    return candidate


def run_case(case, suite_index, case_index, directory):
    instance = case.instance
    plans, failures = {}, {}
    with patch.object(participant, "plan", shared_candidate_factory()):
        for mode, selector in SELECTORS.items():
            with patch.object(participant, "select_candidate", getattr(participant, selector)):
                try:
                    plans[mode] = plan_bundle(instance, "participant", limits=LIMITS)
                except InfeasiblePlan as exc:
                    failures[mode] = str(exc)

    # Only after all choices are final is the scoring oracle constructed.
    state = Statevector.from_instruction(instance.base.circuit)
    truth = {name: float(state.expectation_value(obs).real) for name, obs in instance.targets.items()}
    plan_details = {}
    for mode, prepared in plans.items():
        summary = prepared.summary()
        plan_details[mode] = dict(
            choices={n: t.strategy for n, t in prepared.target_plans.items()},
            target_shots={n: t["physical_shots"] for n,t in summary["targets"].items()},
            experiments=summary["experiments"], physical_shots=summary["physical_shots"],
            maximum_experiment_width=summary["maximum_experiment_width"],
            targets={n: dict(
                gate_cuts=t["gate_cuts"], decision=t["decision"],
                maximum_qpd_overhead=t["maximum_qpd_overhead"],
                shot_weighted_two_qubit_gates=t["shot_weighted_two_qubit_gates"],
            ) for n,t in summary["targets"].items()},
        )
    if suite_index == 0 and case_index == 0 and "edge" in plans:
        write_plan_artifacts(instance, plans["edge"], directory / "example-plan", "edge")

    rows = []
    for rep in range(REPEATS):
        seed = int(np.random.SeedSequence([SAMPLING_SEED, suite_index, case_index, rep]).generate_state(1)[0])
        identical = {}
        for mode in SELECTORS:
            row = dict(case_id=case.case_id, mode=mode, allocation="coefficient",
                       replicate=rep, sampling_seed=seed)
            rows.append(row)
            if mode in failures:
                row.update(status="infeasible", reason=failures[mode])
                continue
            prepared = plans[mode]
            key = tuple((name, t.strategy) for name, t in prepared.target_plans.items())
            if key in identical:
                source_mode, record = identical[key]
                row.update(record, replay_source=source_mode)
                continue
            measured = execute_bundle(instance, prepared, seed=seed)
            assert measured["physical_shots"] == sum(v["physical_shots"] for v in measured["targets"].values()) == SHOTS
            assert measured["qiskit_reconstruction_agrees"]
            targets = {}
            for name, value in measured["targets"].items():
                targets[name] = {k: value[k] for k in (
                    "estimate", "sampling_interval", "sampling_standard_error_approx",
                    "confidence", "physical_shots", "qiskit_reconstruction_agrees", "seed")}
                targets[name].update(ideal_reference=truth[name],
                                     squared_error=(value["estimate"] - truth[name])**2)
            # Only plan fields needed by the official scorer are repeated here.
            record = dict(
                status="ok", targets=targets, confidence=measured["confidence"],
                target_confidence=measured["target_confidence"], physical_shots=measured["physical_shots"],
                shot_budget=SHOTS, mse=float(np.mean([t["squared_error"] for t in targets.values()])),
                plan={k: plan_details[mode][k] for k in ("physical_shots","maximum_experiment_width")},
            )
            row.update(record, replay_source=mode)
            identical[key] = (mode, record)
    return dict(case_id=case.case_id, planning_failures=failures, plans=plan_details, rows=rows)


def write_csv(path, rows):
    if rows:
        with path.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(dict.fromkeys(k for row in rows for k in row)))
            writer.writeheader()
            writer.writerows(rows)


def compare_pairs(document, scores, records, path):
    """Descriptive paired effects with the official equal-strata weighting."""
    methods = {m["mode"]: {c["case_id"]: c for c in m["cases"]} for m in scores["methods"]}
    all_pairs, totals = [], {}
    for control in ("starter", "workbook_average", "calibrated_mean"):
        counts = dict(better=0, tied=0, worse=0, incomplete=0, changed_cases=0, changed_targets=0)
        common = []
        for rec, desc in zip(records, document["cases"], strict=True):
            cid = desc["case_id"]
            edge, other = methods["edge"][cid], methods[control][cid]
            row = dict(case_id=cid, comparator=control,
                       edge_rmse=edge["rmse"], comparator_rmse=other["rmse"])
            all_pairs.append(row)
            if not (edge["complete"] and other["complete"]):
                counts["incomplete"] += 1
                row["outcome"] = "incomplete"
                continue
            common.append(cid)
            choices = rec["plans"]
            changed = sum(choices["edge"]["choices"][n] != choices[control]["choices"][n]
                          for n in desc["target_names"])
            counts["changed_cases"] += int(bool(changed))
            counts["changed_targets"] += changed
            delta = edge["rmse"] - other["rmse"]
            outcome = "tied" if abs(delta) <= 1e-12 else ("better" if delta < 0 else "worse")
            counts[outcome] += 1
            row.update(rmse_difference=delta, outcome=outcome, changed_targets=changed,
                       edge_choices=",".join(choices["edge"]["choices"].values()),
                       comparator_choices=",".join(choices[control]["choices"].values()))
        stratum = {c["case_id"]: (c["family"], c["stratum"]) for c in document["cases"]}
        groups = sorted({stratum[cid] for cid in common})
        for mode in ("edge", control):
            within = [np.mean([methods[mode][cid]["mse"] for cid in common if stratum[cid] == g]) for g in groups]
            counts[f"common_strata_rmse_{mode}"] = float(np.sqrt(np.mean(within))) if within else None
        counts["common_complete_cases"] = len(common)
        totals[control] = counts
    write_json(path / "paired-summary.json", totals)
    write_csv(path / "paired-cases.csv", all_pairs)


def run_suite(name, specs, index, root):
    directory = root / name
    manifest = directory / "suite" / "manifest.json"
    if not manifest.exists():
        generated = [case_from_spec(s, shots=SHOTS) for s in specs]
        save_suite(generated, manifest.parent, provenance={"comparison": name, "specifications": specs})
    cases = load_suite(manifest)
    records = []
    for i, case in enumerate(cases):
        checkpoint = directory / "cases" / f"{case.case_id}.json"
        if not checkpoint.exists():
            print(f"[{name} {i+1}/{len(cases)}] {case.case_id}", flush=True)
            atomic_json(checkpoint, run_case(case, index, i, directory))
        records.append(json.loads(checkpoint.read_text()))
    rows = [row for record in records for row in record["rows"]]
    document = dict(schema="wqcc-evaluation-v2", environment=environment(), modes=list(SELECTORS),
                    cases=[case_description(c) for c in cases], allocations=["coefficient"],
                    sampling_seed=SAMPLING_SEED, replicates=REPEATS, rows=rows)
    write_json(directory / "evaluation.json", document)
    flat = []
    for row in rows:
        base = {k: row.get(k) for k in ("case_id","mode","replicate","sampling_seed","status","replay_source","physical_shots","reason")}
        for target, fields in row.get("targets", {"": {}}).items():
            flat.append(dict(**base, target=target, target_shots=fields.get("physical_shots"),
                             estimate=fields.get("estimate"), ideal_reference=fields.get("ideal_reference"),
                             squared_error=fields.get("squared_error")))
    write_csv(directory / "evaluation.csv", flat)
    scores = write_report(document, directory)
    compare_pairs(document, scores, records, directory)


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--output", type=Path, default=ROOT / "benchmark" / "results")
    directory = args.parse_args().output
    lock = directory / "design.json"
    frozen = design()
    # Convert tuples to lists before comparing with previously serialized state.
    frozen = json.loads(json.dumps(frozen))
    if lock.exists():
        if json.loads(lock.read_text()) != frozen:
            raise RuntimeError("Frozen source, environment or design has changed; use a fresh --output directory.")
    else:
        atomic_json(lock, frozen)
    run_suite("validation", suite_specs("validation", VALIDATION_SEED, "smoke"), 0, directory)
    run_suite("noise-sweep", list(diagnostic_specs()), 1, directory)


if __name__ == "__main__":
    main()
