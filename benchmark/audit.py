"""Audit saved WQCC evidence and summarize paired sampling variation, without rerunning Aer."""
import argparse
import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path
from statistics import mean
from subprocess import check_output


ARCHIVED_DESIGN_DIGEST = "a6cafe8d226c9c7eb11cf1230e9fdbe59bcb874ee91461e53f44f75b538f97a7"
ARCHIVED_SOURCE_REVISION = "141c50bc31dae56547b5a6639a4c8aa571ab2532"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def audit(directory):
    read = lambda path: json.loads(path.read_text())
    root = Path(__file__).resolve().parents[1]
    design_file = directory / "design.json"
    design = read(design_file)
    archived_design = digest(design_file) == ARCHIVED_DESIGN_DIGEST
    for name, expected in design["source_sha256"].items():
        if digest(root / name) == expected:
            continue
        if archived_design:
            # The published design predates the selectable final planner.
            # Its recorded checksums still verify against the original source.
            source = check_output(["git", "show", f"{ARCHIVED_SOURCE_REVISION}:{name}"], cwd=root)
            if hashlib.sha256(source).hexdigest() == expected:
                continue
        raise ValueError(f"frozen source mismatch: {name}")
    report = {}
    for suite in ("validation", "noise-sweep"):
        folder = directory / suite
        cases = read(folder / "suite" / "manifest.json")["cases"]
        circuit_hashes = defaultdict(set)
        targets = defaultdict(set)
        for case in cases:
            if digest(folder / "suite" / case["circuit_file"]) != case["circuit_sha256"]:
                raise ValueError("changed circuit: " + case["case_id"])
            family = case["instance"]["family"]
            circuit_hashes[family].add(case["circuit_sha256"])
            targets[family].add(json.dumps(case["targets"]))
        if suite == "noise-sweep":
            assert all(len(x) == 1 for x in [*circuit_hashes.values(), *targets.values()])
        evidence = read(folder / "evaluation.json")
        methods = evidence["modes"]
        reps = evidence["replicates"]
        ids = [c["case_id"] for c in evidence["cases"]]
        rows = {(r["case_id"],r["mode"],r["replicate"]):r for r in evidence["rows"]}
        assert len(rows) == len(evidence["rows"]) == len(ids) * len(methods) * reps
        checkpoints = {}
        for case in cases:
            cid = case["case_id"]
            checkpoint = folder / "cases" / f"{cid}.json"
            saved = read(checkpoint)
            canonical = json.dumps(saved["plans"], sort_keys=True, separators=(",", ":")).encode()
            assert all(row == rows[cid,row["mode"],row["replicate"]] for row in saved["rows"])
            checkpoints[cid] = dict(record_file_sha256=digest(checkpoint),
                                    plan_summary_sha256=hashlib.sha256(canonical).hexdigest())
        consumed = unique = 0
        for cid in ids:
            for rep in range(reps):
                paired = [rows[cid, m, rep] for m in methods]
                assert len({r["sampling_seed"] for r in paired}) == 1
                for row in paired:
                    if row["status"] != "ok":
                        continue
                    assert row["physical_shots"] == sum(v["physical_shots"] for v in row["targets"].values()) == design["shots"]
                    assert all(v["qiskit_reconstruction_agrees"] for v in row["targets"].values())
                    source = rows[cid, row["replay_source"], rep]
                    assert row["targets"] == source["targets"]
                    consumed += row["physical_shots"]
                    if source["mode"] == row["mode"]:
                        unique += row["physical_shots"]
        group = {c["case_id"]:(c["family"],c["stratum"]) for c in evidence["cases"]}
        pairs = {}
        for control in (m for m in methods if m != "edge"):
            common = [cid for cid in ids if all(
                rows[cid,m,r]["status"] == "ok" for m in (control,"edge") for r in range(reps))]
            strata = sorted({group[c] for c in common})
            deltas = []
            for r in range(reps):
                def rmse(mode):
                    return math.sqrt(mean(mean(rows[c,mode,r]["mse"] for c in common if group[c] == s) for s in strata))
                deltas.append(rmse("edge") - rmse(control))
            pairs[control] = {"common_complete_cases":len(common),
                              "paired_per_repetition_macro_rmse_edge_minus_control":deltas,
                              "min":min(deltas), "max":max(deltas)}
        report[suite] = {
            "input_manifest_sha256":digest(folder / "suite" / "manifest.json"),
            "case_digests":checkpoints,
            "all_rows":len(rows), "per_policy_equivalent_shots_sum_across_methods":consumed,
            "aer_shots_actually_sampled_after_replaying_identical_bundles":unique,
            "observed_sampling_variation_on_fixed_cases":pairs,
        }
    report["interpretation"] = ("Differences across five paired seeds concern these same fixed circuits. "
                                "Their minimum and maximum are descriptive, not a confidence interval. "
                                "Each per-repeat RMSE takes a square root before repeats are combined, so "
                                "their mean need not equal the official pooled macro RMSE difference.")
    path = directory / "audit.json"
    path.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent/"results")
    print(json.dumps(audit(parser.parse_args().output), indent=2))
