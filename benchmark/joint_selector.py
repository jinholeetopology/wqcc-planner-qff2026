"""Construct an executable WQCC bundle by scoring its actual integer allocation.

This research policy is exhaustive over the official three per-target strategies.
The product envelope bounds sampling variance only; squared CX exposure is a
heuristic for hardware bias. Custom calibration tables guide selection. An
execution backend must use the corresponding channel model for a matched test.
"""
from __future__ import annotations

import argparse
from collections import Counter
from collections.abc import Mapping
from dataclasses import dataclass
from itertools import product
import json
from math import fsum, isfinite
from pathlib import Path
import sys
from time import perf_counter

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'python'))
from wqcc_planner import engine, participant
from wqcc_planner.benchmark import load_suite
from wqcc_planner.bundle import (
    BundlePlan, MultiObservableInstance, _constant_plan, _observable_spec, execute_bundle, validate_bundle,
)
from wqcc_planner.engine import ExecutionPlan, InfeasiblePlan, Limits
from wqcc_planner.statistics import allocate_shots

STRATEGIES = ('direct', 'auto_cut', 'structured_cut')


@dataclass
class Candidate:
    plan: ExecutionPlan
    weights: list[float]
    exposures: list[float]


def _target_pool(target, limits, rates):
    constant = _constant_plan(target, 'constant', 'coefficient')
    if constant is not None:
        return [Candidate(constant, [], [])]
    candidates, rejections = [], []
    for strategy in STRATEGIES:
        try:
            plan = engine.plan(target, strategy, 'coefficient', limits=limits)
        except InfeasiblePlan as exc:
            rejections.append(f'{strategy}: {exc}')
            continue
        indices = [i for _, group in plan.products for i in group]
        if sorted(indices) != list(range(len(plan.experiments))):
            raise ValueError('The sampling envelope requires disjoint parity experiments')
        exposures = []
        for experiment in plan.experiments:
            circuit = experiment.circuit
            counts = Counter(tuple(circuit.find_bit(q).index for q in ins.qubits)
                             for ins in circuit.data if ins.operation.name == 'cx')
            exposures.append(fsum(count * rates[edge] for edge, count in counts.items()))
        candidates.append(Candidate(plan, [e.weight for e in plan.experiments], exposures))
    if not candidates:
        raise InfeasiblePlan('No feasible target candidate: ' + ' / '.join(rejections))
    return candidates


def _target_parts(candidate, ledger):
    if not ledger:
        return dict(target_shots=0, variance_envelope=0.0, cx_exposure=0.0, score=0.0)
    envelope = fsum(float(coeff)**2 / min(ledger[i] for i in group)
                    for coeff, group in candidate.plan.products)
    total = sum(ledger)
    exposure = fsum(n * u for n, u in zip(ledger, candidate.exposures, strict=True)) / total
    return dict(target_shots=total, variance_envelope=envelope, cx_exposure=exposure,
                score=envelope + exposure**2)


def plan_joint_bundle(instance: MultiObservableInstance, *, limits: Limits | None = None,
                      edge_rates: Mapping[tuple[int, int], float] | None = None) -> BundlePlan:
    """Minimize the mean product-envelope plus squared-exposure score without measurements.

    Supply one finite CX depolarizing parameter in [0,1] per directed physical
    edge, or omit edge_rates for the workbook's default synthetic profile.
    Constant targets cost zero. Return a normal BundlePlan for execute_bundle.
    """
    began = perf_counter()
    limits = limits or Limits()
    edges = {tuple(e) for e in instance.base.hardware.edges(instance.base.max_width)}
    if edge_rates is None:
        rates = {e: participant._cx_rate(instance.base.hardware.two_qubit_error, e) for e in edges}
    else:
        rates = dict(edge_rates)
    if set(rates) != edges or any(not isfinite(r) or not 0 <= r <= 1 for r in rates.values()):
        raise ValueError('Provide one finite CX rate in [0,1] for every directed physical edge')
    pools = [_target_pool(instance.target_instance(name), limits, rates) for name in instance.targets]
    best = None
    best_key = None
    feasible = 0
    for combination in product(*pools):
        weights = [weight for c in combination for weight in c.weights]
        if (len(weights) > limits.max_experiments or
                len(weights)*limits.min_shots_per_experiment > instance.base.shots):
            continue
        shots = allocate_shots(weights, instance.base.shots, limits.min_shots_per_experiment)
        start = 0
        ledgers, details = [], []
        for candidate in combination:
            stop = start + len(candidate.weights)
            ledger = shots[start:stop]
            ledgers.append(ledger)
            details.append(_target_parts(candidate, ledger))
            start = stop
        feasible += 1
        score = fsum(p['score'] for p in details) / len(details)
        order = tuple(STRATEGIES.index(c.plan.strategy) if c.plan.strategy in STRATEGIES else -1
                      for c in combination)
        key = (score, sum(c.plan.strategy not in {'direct', 'constant'} for c in combination),
               len(shots), order)
        if best_key is None or key < best_key:
            best_key = key
            best = combination, ledgers, details
    if best is None:
        raise InfeasiblePlan('No combination meets the global experiment cap and minimum-shot budget')
    combination, ledgers, details = best
    plans = {}
    for name, candidate, ledger, parts in zip(instance.targets, combination, ledgers, details, strict=True):
        prepared = candidate.plan
        for exp, count in zip(prepared.experiments, ledger, strict=True):
            exp.shots = count
        prepared.metadata.update(shot_allocation_min=min(ledger, default=0),
                                 shot_allocation_max=max(ledger, default=0),
                                 allocation_scope='all targets jointly', bundle_target=name,
                                 shared_physical_shot_budget=instance.base.shots,
                                 allocated_target_shots=sum(ledger), joint_score_components=parts)
        plans[name] = prepared
    result = BundlePlan(instance.instance_id, 'joint_envelope_edge', 'coefficient', plans,
                        {name: _observable_spec(obs) for name, obs in instance.targets.items()},
                        dict(planning_seconds=perf_counter()-began, feasible_bundles=feasible,
                             max_experiments=limits.max_experiments, proxy_score=best_key[0],
                             shared_physical_shot_budget=instance.base.shots,
                             measurement_reuse_across_targets=False,
                             allocation_scope='all targets jointly'))
    validate_bundle(instance, result)
    return result


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('manifest', type=Path, help='an exported WQCC suite manifest')
    ap.add_argument('--case', required=True, help='case ID within the manifest')
    ap.add_argument('--seed', type=int, help='also execute the selected bundle with this Aer seed')
    args = ap.parse_args()
    matches = [c for c in load_suite(args.manifest) if c.case_id == args.case]
    if not matches:
        ap.error(f'case not found: {args.case}')
    request = matches[0].instance
    bundle = plan_joint_bundle(request)
    output = dict(case=args.case, score=bundle.metadata['proxy_score'], feasible=bundle.metadata['feasible_bundles'],
                  targets={name: dict(strategy=p.strategy, settings=len(p.experiments),
                                      **p.metadata['joint_score_components']) for name, p in bundle.target_plans.items()})
    if args.seed is not None:
        measured = execute_bundle(request, bundle, seed=args.seed)
        output['execution'] = dict(physical_shots=measured['physical_shots'],
                                   reconstruction_agrees=measured['qiskit_reconstruction_agrees'],
                                   estimates={n: v['estimate'] for n, v in measured['targets'].items()})
    print(json.dumps(output, indent=2))


if __name__ == '__main__':
    main()
