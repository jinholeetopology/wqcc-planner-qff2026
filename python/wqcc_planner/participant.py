"""Workbook controls and a physical-edge-aware participant planner.

The edge rule changes only the two-qubit exposure term of the Workbook 3
score. It consumes no pilot measurements and has no access to ideal targets.
"""
import time
from collections import Counter
from collections.abc import Callable
from math import fsum
from .instances import Instance
from .engine import ExecutionPlan, InfeasiblePlan, Limits, plan


def candidate_features(candidate: ExecutionPlan) -> dict:
    summary = candidate.summary()
    return {key: summary[key] for key in (
        "maximum_qpd_overhead", "maximum_two_qubit_depth", "experiments",
        "maximum_experiment_width", "shot_weighted_two_qubit_gates")}


def select_starter(instance: Instance, candidates: list[ExecutionPlan]) -> ExecutionPlan:
    """Official starter: prefer direct execution, then overhead and depth."""
    if not candidates:
        raise InfeasiblePlan("no candidate passed the resource constraints")
    return min(candidates, key=lambda c: (
        c.strategy != "direct", c.summary()["maximum_qpd_overhead"],
        c.summary()["maximum_two_qubit_depth"]))


def physical_cx_load(candidate: ExecutionPlan) -> Counter[tuple[int, int]]:
    """Shot-weighted compiled CX multiplicity on directed physical edges."""
    load = Counter()
    for experiment in candidate.experiments:
        circuit = experiment.circuit
        for instruction in circuit.data:
            if instruction.operation.name == "cx":
                a, b = (circuit.find_bit(qubit).index for qubit in instruction.qubits)
                load[a, b] += experiment.shots
    return load


def _cx_rate(base_rate: float, edge: tuple[int, int]) -> float:
    # This is the depolarizing channel parameter injected by engine._noise_model.
    a, b = edge
    return base_rate * (1 + 0.1 * (a + b))


def _components(instance: Instance, summary: dict, exposure: float) -> dict:
    # The workbook uses the target's provisional budget before bundle allocation.
    sampling_proxy = summary["maximum_qpd_overhead"] / instance.shots
    noise_proxy = exposure ** 2
    return dict(sampling_proxy=sampling_proxy, noise_proxy=noise_proxy,
                proxy_score=sampling_proxy + noise_proxy)


def proxy_components(instance: Instance, candidate: ExecutionPlan, *, edge_resolved: bool) -> dict:
    """Workbook score or its edge-resolved variant; neither is measured MSE."""
    summary = candidate.summary()
    shots = max(1, summary["physical_shots"])
    rate = instance.hardware.two_qubit_error
    if edge_resolved:
        exposure = fsum(count * _cx_rate(rate, edge)
                        for edge, count in physical_cx_load(candidate).items()) / shots
    else:
        average_gates = summary["shot_weighted_two_qubit_gates"] / shots
        exposure = rate * average_gates
    return _components(instance, summary, exposure)


def calibrated_mean_components(instance: Instance, candidate: ExecutionPlan) -> dict:
    """Location-blind control, using the topology-wide mean native CX rate."""
    edges = instance.hardware.edges(instance.max_width)
    rate = instance.hardware.two_qubit_error
    mean_rate = fsum(_cx_rate(rate, (a, b)) for a, b in edges) / max(1, len(edges))
    summary = candidate.summary()
    average_cx = sum(physical_cx_load(candidate).values()) / max(1, summary["physical_shots"])
    return _components(instance, summary, mean_rate * average_cx)


def _best_by_proxy(candidates: list[ExecutionPlan], components: Callable[[ExecutionPlan], dict]) -> ExecutionPlan:
    if not candidates:
        raise InfeasiblePlan("no candidate passed the resource constraints")
    return min(candidates, key=lambda c: (
        components(c)["proxy_score"], c.strategy != "direct", len(c.experiments)))


def select_average(instance: Instance, candidates: list[ExecutionPlan]) -> ExecutionPlan:
    """Official Workbook 3 demonstration: one nominal two-qubit error rate."""
    return _best_by_proxy(candidates, lambda c: proxy_components(instance, c, edge_resolved=False))


def select_calibrated_mean(instance: Instance, candidates: list[ExecutionPlan]) -> ExecutionPlan:
    """Use the actual mean CX rate but hide which edges each circuit uses."""
    return _best_by_proxy(candidates, lambda c: calibrated_mean_components(instance, c))


def select_candidate(instance: Instance, candidates: list[ExecutionPlan]) -> ExecutionPlan:
    """Rank plans using compiled physical CX locations and provisional shot weights."""
    return _best_by_proxy(candidates, lambda c: proxy_components(instance, c, edge_resolved=True))


def build_plan(instance: Instance, allocation: str = "coefficient", *, limits: Limits | None = None) -> ExecutionPlan:
    began = time.perf_counter()
    candidates, rejected = [], []
    for strategy in ("direct", "auto_cut", "structured_cut"):
        try:
            candidates.append(plan(instance, strategy, allocation, limits=limits))
        except InfeasiblePlan as error:
            rejected.append({"strategy": strategy, "reason": str(error)})
    chosen = select_candidate(instance, candidates)
    chosen.metadata["candidate_features"] = [dict(strategy=c.strategy, **candidate_features(c)) for c in candidates]
    chosen.metadata["rejected_candidates"] = rejected
    chosen.metadata["participant_hook"] = "wqcc_planner.participant.select_candidate"
    chosen.metadata["chosen_candidate_planning_seconds"] = chosen.metadata["planning_seconds"]
    chosen.metadata["planning_seconds"] = time.perf_counter() - began
    return chosen
