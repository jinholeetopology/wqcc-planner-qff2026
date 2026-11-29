"""Stop spending shots on subexperiments that cannot change the answer.

Two facts about a product-form cut reconstruction are used. Both hold on every
data set, with or without noise, so they change sampling variance and nothing else.

1. A subexperiment whose parity mask touches no measured classical bit returns
   +1 on every shot. This happens for every fragment that carries no part of the
   observable and whose QPD term does not measure.
2. Substituting those constants merges monomials that then differ only in sign,
   and they cancel. A subexperiment left without any monomial needs no shots,
   provided that physically identical subexperiments share one sample.
"""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, replace
import math
from typing import Any, Iterable, Sequence

from qiskit import QuantumCircuit

from .engine import ExecutionPlan, Experiment, TermPlan
from .statistics import allocate_shots

Monomial = tuple[float, tuple[int, ...]]


def written_clbits(circuit: QuantumCircuit) -> int:
    """Bit mask of the classical bits that some measurement writes."""
    mask = 0
    for instruction in circuit.data:
        if instruction.operation.name == "measure":
            for clbit in instruction.clbits:
                mask |= 1 << circuit.find_bit(clbit).index
        elif instruction.clbits:
            raise ValueError("classically controlled instructions are not supported")
    return mask


def is_structural_constant(circuit: QuantumCircuit, parity_mask: int) -> bool:
    """True when the parity reads no measured bit, so every shot gives +1."""
    return parity_mask & written_clbits(circuit) == 0


@dataclass(frozen=True)
class Folded:
    """A reconstruction after substituting the constant streams.

    ``targets`` keeps the caller's stream numbering. ``live`` streams still occur
    in some monomial, ``dead`` streams are measured but cancelled out, and
    ``constant`` streams never needed measuring.
    """
    targets: tuple[tuple[Monomial, ...], ...]
    constant: tuple[int, ...]
    live: tuple[int, ...]
    dead: tuple[int, ...]

    def compact(self) -> tuple[list[list[Monomial]], list[int]]:
        """Targets renumbered over the live streams only, and that numbering."""
        position = {stream: index for index, stream in enumerate(self.live)}
        return ([[(coefficient, tuple(position[s] for s in word)) for coefficient, word in terms]
                 for terms in self.targets], list(self.live))

    def slope(self, stream: int) -> float:
        """Largest possible sensitivity of any target to this stream's mean."""
        return max((math.fsum(abs(c) * word.count(stream) for c, word in terms)
                    for terms in self.targets), default=0.0)


def fold(targets: Sequence[Sequence[tuple[float, Sequence[int]]]], constant: Iterable[int],
         *, streams: int | None = None, relative_tolerance: float = 1e-12) -> Folded:
    """Substitute +1 for the constant streams and merge monomials that coincide."""
    fixed = frozenset(constant)
    seen = set(fixed)
    folded = []
    for terms in targets:
        scale = max((abs(coefficient) for coefficient, _ in terms), default=0.0)
        merged = defaultdict(list)
        for coefficient, word in terms:
            seen.update(word)
            merged[tuple(sorted(s for s in word if s not in fixed))].append(float(coefficient))
        kept = []
        for word, coefficients in merged.items():
            total = math.fsum(coefficients)
            if not word or abs(total) > relative_tolerance * scale:
                kept.append((total, word))
        kept.sort(key=lambda term: (len(term[1]) > 0, term[1]))
        folded.append(tuple(kept))
    everything = set(range(streams)) if streams is not None else seen
    live = {s for terms in folded for _, word in terms for s in word}
    return Folded(tuple(folded), tuple(sorted(fixed)), tuple(sorted(live)),
                  tuple(sorted(everything - live - fixed)))


def structural_constants(streams: Sequence[Any]) -> list[int]:
    """Indices of streams (objects with ``circuit`` and ``parity_mask``) that always give +1."""
    return [index for index, stream in enumerate(streams)
            if is_structural_constant(stream.circuit, stream.parity_mask)]


def simplify(streams: Sequence[Any], targets: Sequence[Sequence[tuple[float, Sequence[int]]]]) -> Folded:
    """Fold a pooled reconstruction over its measurement-free streams."""
    return fold(targets, structural_constants(streams), streams=len(streams))


def signature(circuit: QuantumCircuit, parity_mask: int) -> tuple:
    """Two subexperiments with equal signatures are the same physical measurement."""
    registers = tuple((register.name, register.size) for register in circuit.cregs)
    body = tuple((instruction.operation.name,
                  tuple(round(float(p), 12) for p in instruction.operation.params),
                  tuple(circuit.find_bit(q).index for q in instruction.qubits),
                  tuple(circuit.find_bit(c).index for c in instruction.clbits))
                 for instruction in circuit.data if instruction.operation.name != "barrier")
    return parity_mask, circuit.num_qubits, registers, body


def merge_plans(instance_id: str, plans: Sequence[ExecutionPlan], *, strategy: str,
                allocation: str, metadata: dict[str, Any] | None = None) -> ExecutionPlan:
    """Concatenate plans for disjoint groups of Pauli terms into one plan."""
    experiments, terms, products = [], [], []
    constant = 0.0
    for plan in plans:
        offset, term_offset = len(experiments), len(terms)
        experiments.extend(replace(e, term=e.term + term_offset) for e in plan.experiments)
        terms.extend(TermPlan(t.pauli, t.observable_coefficient, t.qpd_coefficients, t.subobservables,
                              {label: [i + offset for i in indices]
                               for label, indices in t.experiment_indices.items()})
                     for t in plan.terms)
        products.extend((coefficient, [i + offset for i in indices]) for coefficient, indices in plan.products)
        constant += plan.constant
    decisions = {plan.decision for plan in plans}
    decision = "cut" if "cut" in decisions else next(iter(decisions), "constant")
    return ExecutionPlan(instance_id, strategy, decision, allocation, experiments, terms,
                         products, constant, dict(metadata or {}))


def pool_plan(plan: ExecutionPlan, *, budget: int | None = None, minimum: int = 2) -> ExecutionPlan:
    """Share one sample between identical subexperiments and reweight by what survives.

    Experiments with the same compiled circuit and parity mask become one
    experiment, so monomials that cancel after folding cancel exactly in the
    data as well. Each pooled experiment's weight is the sum of |coefficient|
    over the folded monomials that still contain it: zero for measurement-free
    and cancelled experiments, which then receive only the mandatory floor.
    Two factors of one product are never pooled together, because the product
    of a sample mean with itself is a biased estimate of the squared mean.
    """
    classes: dict[tuple, int] = {}
    pooled: list[Experiment] = []
    mapping: dict[int, int] = {}

    def assign(index: int, repeat: int) -> None:
        experiment = plan.experiments[index]
        key = (signature(experiment.circuit, experiment.parity_mask), repeat)
        if key not in classes:
            classes[key] = len(pooled)
            pooled.append(replace(experiment, weight=0.0, shots=0))
        mapping[index] = classes[key]

    for _, indices in plan.products:
        used: dict[tuple, int] = defaultdict(int)
        for index in indices:
            if index in mapping:
                raise ValueError("an experiment may belong to one product only")
            experiment = plan.experiments[index]
            base = signature(experiment.circuit, experiment.parity_mask)
            assign(index, used[base])
            used[base] += 1
    for index in range(len(plan.experiments)):
        if index not in mapping:
            assign(index, -1 - index)

    products = [(coefficient, [mapping[i] for i in indices]) for coefficient, indices in plan.products]
    terms = [TermPlan(t.pauli, t.observable_coefficient, t.qpd_coefficients, t.subobservables,
                      {label: [mapping[i] for i in indices] for label, indices in t.experiment_indices.items()})
             for t in plan.terms]
    folded = simplify(pooled, [[(coefficient, tuple(indices)) for coefficient, indices in products]])
    for index, experiment in enumerate(pooled):
        experiment.weight = folded.slope(index)
    total = budget if budget is not None else sum(e.shots for e in plan.experiments)
    if pooled and any(e.weight > 0 for e in pooled) and total >= minimum * len(pooled):
        for experiment, shots in zip(pooled, allocate_shots([e.weight for e in pooled], total, minimum)):
            experiment.shots = shots
    counts = [e.shots for e in pooled]
    metadata = {**plan.metadata,
                "pooling": dict(experiments_before=len(plan.experiments), experiments_after=len(pooled),
                                measurement_free=len(folded.constant), cancelled=len(folded.dead),
                                live=len(folded.live), products_before=len(products),
                                products_after_folding=sum(1 for _, word in folded.targets[0] if word)),
                "shot_allocation_min": min(counts, default=0),
                "shot_allocation_max": max(counts, default=0)}
    return ExecutionPlan(plan.instance_id, plan.strategy, plan.decision, plan.allocation,
                         pooled, terms, products, plan.constant, metadata)
