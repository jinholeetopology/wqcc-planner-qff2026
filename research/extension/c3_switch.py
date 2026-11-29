"""Calibrate a selective cut decision on independent circuit clusters.

Run with the WQCC Python environment. The calibration cohort selects the rule
before any test circuit is scored. Calibration/test labels are offline exact
finite-shot risks under the simulator, never features in a candidate rule.
"""
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from math import fsum, sqrt
from pathlib import Path
import argparse
import json
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "benchmark"))

from followup import FAMILIES, LIMITS, SHOTS, allocate_shots, case_from_spec, engine, fresh_profiles, specs
from modular_moments import circuit_key, parity_mean, target_risk
from qiskit.quantum_info import Statevector
import numpy as np
from scipy.stats import beta

RULES = ("both_profiles", "center_only", "center_spin_modular")
MASTER_SEED = 81104277
N_CAL, N_TEST = 48, 24
ALPHA, DELTA = 0.25, 0.05
TOL = 1e-12


def permits(rule, family, profile):
    if rule == "both_profiles":
        return True
    if rule == "center_only":
        return profile == "center"
    if rule == "center_spin_modular":
        return profile == "center" and family in {"spin", "modular"}
    raise ValueError(rule)


def new_circuits(rng, number):
    # Draw family and generator seed independently; profiles are paired within a draw.
    return [(str(rng.choice(FAMILIES)), int(rng.integers(1, 2**30)))
            for _ in range(number)]


def population_risk(plans, means, ideal):
    weights = [exp.weight for plan in plans for exp in plan.experiments]
    ledger = allocate_shots(weights, SHOTS, LIMITS.min_shots_per_experiment)
    offset = 0
    risks = []
    for plan, vector, ref in zip(plans, means, ideal, strict=True):
        end = offset + len(plan.experiments)
        risks.append(target_risk(plan, vector, ref, ledger[offset:end])["mse"])
        offset = end
    assert sum(ledger) == SHOTS and offset == len(ledger)
    return fsum(risks) / len(risks)


def evaluate_circuit(item):
    family, seed = item
    spec = next(s for s in specs() if s["kwargs"]["family"] == family)
    spec["case_id"] = f"c3-{family}-{seed}"
    spec["kwargs"]["seed"] = seed
    inst = case_from_spec(spec, shots=SHOTS).instance
    names = list(inst.targets)
    assert names == ["primary", "magnetization_z"]
    direct = [engine.plan(inst.target_instance(name), "direct", "coefficient", limits=LIMITS)
              for name in names]
    cut = engine.plan(inst.target_instance(names[0]), "structured_cut", "coefficient", limits=LIMITS)
    # All candidate identities and rules are fixed before the scoring oracle.
    state = Statevector.from_instruction(inst.base.circuit)
    ideal = [float(state.expectation_value(inst.targets[name]).real) for name in names]
    profiles = {}
    for label, rates in fresh_profiles(inst.base.hardware).items():
        cache = {}
        vectors = []
        for plan in [*direct, cut]:
            vector = []
            for exp in plan.experiments:
                key = circuit_key(exp.circuit, exp.parity_mask)
                if key not in cache:
                    cache[key] = parity_mean(exp.circuit, exp.parity_mask, inst.base.hardware,
                                             edge_rates=rates)
                vector.append(cache[key])
            vectors.append(vector)
        d = population_risk(direct, vectors[:2], ideal)
        c = population_risk([cut, direct[1]], [vectors[2], vectors[1]], ideal)
        profiles[label] = {"direct": d, "cut": c, "difference": c - d}
    return {"family": family, "seed": seed, "profiles": profiles}


def upper(failures, count, tail):
    if count == 0 or count == failures:
        return 1.0
    return float(beta.ppf(1-tail, failures+1, count-failures))


def score_rule(rows, rule):
    cluster_switches = harmful = switches = 0
    losses, direct_losses = [], []
    for row in rows:
        changed = []
        for profile, outcome in row["profiles"].items():
            switch = rule != "direct" and permits(rule, row["family"], profile)
            direct_losses.append(outcome["direct"])
            losses.append(outcome["cut"] if switch else outcome["direct"])
            if switch:
                switches += 1
                changed.append(outcome["difference"])
        cluster_switches += bool(changed)
        harmful += bool(changed and max(changed) > TOL)
    return {"clusters": len(rows), "switched_clusters": cluster_switches, "harmful_clusters": harmful,
            "switched_profiles": switches, "root_risk": sqrt(fsum(losses) / len(losses)),
            "mean_increment": (fsum(losses)-fsum(direct_losses))/len(losses)}


def choose_rule(calibration):
    scored = {}
    for rule in RULES:
        s = score_rule(calibration, rule)
        s["upper"] = upper(s["harmful_clusters"], s["switched_clusters"], DELTA/len(RULES))
        scored[rule] = s
    eligible = [r for r in RULES if scored[r]["upper"] <= ALPHA]
    chosen = max(eligible, key=lambda r: scored[r]["switched_profiles"]) if eligible else "direct"
    return chosen, scored


def run(workers):
    sc, st = np.random.SeedSequence(MASTER_SEED).spawn(2)
    calibration_inputs = new_circuits(np.random.default_rng(sc), N_CAL)
    test_inputs = new_circuits(np.random.default_rng(st), N_TEST)
    assert len(set(s for _, s in calibration_inputs+test_inputs)) == N_CAL+N_TEST
    design = {"seed": MASTER_SEED, "calibration": calibration_inputs, "test": test_inputs,
              "rules": RULES, "tolerance": TOL, "risk_limit": ALPHA, "confidence": 1-DELTA,
              "outcome": "any strictly harmful switched profile within each circuit, conditional "
              "on switching at least one profile", "plans": ["direct|direct","structured_cut|direct"],
              "source": "center and family guards motivated by previous eight published circuits"}
    (HERE/"c3_design.json").write_text(json.dumps(design, indent=2)+"\n")
    with ProcessPoolExecutor(max_workers=workers) as pool:
        calibration = list(pool.map(evaluate_circuit, calibration_inputs, chunksize=1))
        chosen, bounds = choose_rule(calibration)
        print("Calibration complete", chosen, bounds, flush=True)
        test = list(pool.map(evaluate_circuit, test_inputs, chunksize=1))
    results = {"selected": chosen, "calibration_bounds": bounds,
               "test": {r:score_rule(test,r) for r in ("direct",*RULES)},
               "calibration_records": calibration, "test_records": test}
    (HERE/"c3_results.json").write_text(json.dumps(results, indent=2)+"\n")
    print("Independent holdout", results["test"], flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=2)
    run(parser.parse_args().workers)
