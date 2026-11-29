"""Opt-in planner that looks at each observable before deciding what to run.

For every Pauli term it keeps only the gates inside that term's light cone,
lets the existing participant policy choose direct execution or a cut for the
reduced circuit, and finally pools identical subexperiments and takes shots
away from those that cannot change the answer. Planning stays data-free: no
ideal value, noisy value or measurement record is consulted.

Nothing here alters ``participant.build_plan``. Use this module's
``build_plan`` in its place to opt in.
"""
from __future__ import annotations

from dataclasses import replace
import time
from typing import Callable

from qiskit.quantum_info import SparsePauliOp

from . import participant
from .engine import ExecutionPlan, Limits
from .instances import Instance
from .lightcone import compact_term
from .pruning import merge_plans, pool_plan, signature
from .statistics import allocate_shots

Builder = Callable[..., ExecutionPlan]


def _term_groups(instance: Instance, light_cone: bool):
    """Group Pauli terms that end up with the same reduced circuit."""
    groups: dict[tuple, dict] = {}
    constant = 0.0
    for label, raw in instance.observable.simplify().to_list():
        coefficient = float(raw.real)
        if abs(coefficient) < 1e-14:
            continue
        if set(label) == {"I"}:
            constant += coefficient
            continue
        if light_cone:
            term = compact_term(instance.circuit, label)
            circuit, local = term.circuit, term.label
            summary = dict(term.cone.summary(), qubits=list(term.qubits))
        else:
            circuit, local, summary = instance.circuit, label, None
        # Terms whose compact circuits coincide are one physical computation.
        group = groups.setdefault(signature(circuit, 0), dict(circuit=circuit, terms=[], labels=[], light_cone=summary))
        group["terms"].append((local, coefficient))
        group["labels"].append(label)
    return list(groups.values()), constant


def build_plan(instance: Instance, allocation: str = "coefficient", *, limits: Limits | None = None,
               base_builder: Builder = participant.build_plan, light_cone: bool = True,
               pool: bool = True) -> ExecutionPlan:
    """Light-cone reduction per Pauli term, the usual candidate choice, then pooling."""
    began = time.perf_counter()
    groups, constant = _term_groups(instance, light_cone)
    plans, records = [], []
    for group in groups:
        target = replace(instance, circuit=group["circuit"],
                         observable=SparsePauliOp.from_list(group["terms"]))
        chosen = base_builder(target, allocation, limits=limits)
        plans.append(chosen)
        records.append(dict(terms=group["labels"], strategy=chosen.strategy,
                            decision=chosen.decision, experiments=len(chosen.experiments),
                            light_cone=group["light_cone"]))
    strategies = {plan.strategy for plan in plans}
    merged = merge_plans(
        instance.instance_id, plans, allocation=allocation,
        strategy=strategies.pop() if len(strategies) == 1 else "mixed",
        metadata=dict(
            selected_strategy="observable_aware",
            maximum_qpd_overhead=max((p.metadata.get("maximum_qpd_overhead", 1.0) for p in plans), default=1.0),
            gate_cuts=max((p.metadata.get("gate_cuts", 0) for p in plans), default=0),
            logical_fragment_widths=sorted({w for p in plans for w in p.metadata.get("logical_fragment_widths", [])}),
            term_groups=records, light_cone_reduction=light_cone, pooled=pool,
            participant_hook="wqcc_planner.observable_aware.build_plan"))
    merged.constant += constant
    if pool:
        merged = pool_plan(merged, budget=instance.shots)
    elif merged.experiments:
        minimum = (limits or Limits()).min_shots_per_experiment
        weights = [1.0 if allocation == "equal" else e.weight for e in merged.experiments]
        for experiment, shots in zip(merged.experiments, allocate_shots(weights, instance.shots, minimum)):
            experiment.shots = shots
    counts = [e.shots for e in merged.experiments]
    merged.metadata.update(planning_seconds=time.perf_counter() - began,
                           shot_allocation_min=min(counts, default=0),
                           shot_allocation_max=max(counts, default=0))
    return merged
