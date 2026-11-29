"""Drop the gates a Pauli observable cannot see.

The observable is propagated backwards through the circuit one gate at a time
(Heisenberg picture). Each step only conjugates one- and two-qubit Pauli
operators by that gate's own matrix, so the cost is linear in the gate count
and no state or full-circuit simulation is involved.

Per qubit we track which Pauli letters may still act there. That set can only
over-approximate the true operator, so a gate is removed only when it provably
commutes with everything the observable could be at that point. The reduced
circuit therefore has exactly the same ideal expectation value as the input.
"""
from __future__ import annotations

from dataclasses import dataclass, replace
from itertools import product

import numpy as np
from qiskit import QuantumCircuit
from qiskit.quantum_info import Operator, SparsePauliOp

from .instances import Instance

_PAULI = {
    "I": np.eye(2, dtype=complex),
    "X": np.array([[0, 1], [1, 0]], dtype=complex),
    "Y": np.array([[0, -1j], [1j, 0]], dtype=complex),
    "Z": np.array([[1, 0], [0, -1]], dtype=complex),
}
_LETTERS = "IXYZ"
_NO_ACTION = {"barrier", "delay"}
_TOLERANCE = 1e-10


@dataclass(frozen=True)
class LightCone:
    """Which instructions survive, in circuit order, and what was removed."""
    kept: tuple[int, ...]
    dropped: tuple[int, ...]
    input_support: tuple[int, ...]
    multi_qubit_gates: int
    multi_qubit_gates_kept: int

    @property
    def removes_entangling_gate(self) -> bool:
        return self.multi_qubit_gates_kept < self.multi_qubit_gates

    def summary(self) -> dict:
        return dict(instructions_kept=len(self.kept), instructions_dropped=len(self.dropped),
                    multi_qubit_gates=self.multi_qubit_gates,
                    multi_qubit_gates_kept=self.multi_qubit_gates_kept,
                    input_support=list(self.input_support))


def _letters_by_qubit(observable: SparsePauliOp) -> list[set[str]]:
    """Qiskit labels put qubit 0 on the right."""
    letters = [set() for _ in range(observable.num_qubits)]
    for label, coefficient in observable.to_list():
        if coefficient == 0:
            continue
        for qubit, letter in enumerate(reversed(label)):
            if letter != "I":
                letters[qubit].add(letter)
    return letters


def _tensor(letters: tuple[str, ...]) -> np.ndarray:
    """Little-endian over the gate's own qubit arguments, as in Operator(gate)."""
    matrix = np.ones((1, 1), dtype=complex)
    for letter in letters:
        matrix = np.kron(_PAULI[letter], matrix)
    return matrix


def _image(unitary: np.ndarray, letters: tuple[str, ...]) -> dict[tuple[str, ...], complex]:
    """Pauli expansion of U^dagger P U, the operator just before the gate."""
    conjugated = unitary.conj().T @ _tensor(letters) @ unitary
    dimension = unitary.shape[0]
    expansion = {}
    for basis in product(_LETTERS, repeat=len(letters)):
        coefficient = np.trace(_tensor(basis) @ conjugated) / dimension
        if abs(coefficient) > _TOLERANCE:
            expansion[basis] = coefficient
    return expansion


def light_cone(circuit: QuantumCircuit, observable: SparsePauliOp) -> LightCone:
    """Find the instructions that can change the expectation value of ``observable``."""
    if circuit.num_qubits != observable.num_qubits:
        raise ValueError("observable and circuit widths must agree")
    letters = _letters_by_qubit(observable)
    kept, dropped = [], []
    multi = multi_kept = 0
    for index in range(len(circuit.data) - 1, -1, -1):
        instruction = circuit.data[index]
        operation = instruction.operation
        if operation.name in _NO_ACTION:
            dropped.append(index)
            continue
        if instruction.clbits or operation.name in {"measure", "reset"}:
            raise ValueError("light-cone reduction needs a unitary circuit without measurements")
        qubits = [circuit.find_bit(qubit).index for qubit in instruction.qubits]
        multi += len(qubits) > 1
        if not any(letters[qubit] for qubit in qubits):
            dropped.append(index)
            continue
        if len(qubits) > 2:
            # No local Pauli table for wider gates: keep it and assume the worst.
            kept.append(index)
            multi_kept += 1
            for qubit in qubits:
                letters[qubit] = set("XYZ")
            continue
        unitary = Operator(operation).data
        choices = [sorted(letters[qubit]) + ["I"] for qubit in qubits]
        images = {local: _image(unitary, local) for local in product(*choices)
                  if any(letter != "I" for letter in local)}
        unchanged = all(set(image) == {local} and abs(image[local] - 1) <= _TOLERANCE
                        for local, image in images.items())
        if unchanged:
            dropped.append(index)
            continue
        kept.append(index)
        multi_kept += len(qubits) > 1
        updated = [set() for _ in qubits]
        for image in images.values():
            for basis in image:
                for position, letter in enumerate(basis):
                    if letter != "I":
                        updated[position].add(letter)
        for qubit, new in zip(qubits, updated):
            letters[qubit] = new
    return LightCone(tuple(sorted(kept)), tuple(sorted(dropped)),
                     tuple(q for q, found in enumerate(letters) if found), multi, multi_kept)


def reduce_circuit(circuit: QuantumCircuit, observable: SparsePauliOp) -> tuple[QuantumCircuit, LightCone]:
    """Same qubits, only the instructions inside the observable's light cone."""
    cone = light_cone(circuit, observable)
    reduced = circuit.copy_empty_like()
    for index in cone.kept:
        instruction = circuit.data[index]
        reduced.append(instruction.operation, instruction.qubits)
    return reduced, cone


def reduce_instance(instance: Instance) -> Instance:
    """An equivalent instance whose circuit keeps only what its observable can see.

    The instance ID is preserved, so a plan built from the result executes and
    validates against the original instance.
    """
    reduced, cone = reduce_circuit(instance.circuit, instance.observable)
    return replace(instance, circuit=reduced,
                   metadata={**instance.metadata, "light_cone": cone.summary()})


@dataclass(frozen=True)
class CompactTerm:
    """One Pauli term on just the qubits its light cone touches.

    ``qubits[i]`` is the original index of compact qubit ``i``. ``label`` is the
    Pauli string on the compact register, qubit 0 on the right as in Qiskit.
    """
    circuit: QuantumCircuit
    qubits: tuple[int, ...]
    label: str
    cone: LightCone


def compact_term(circuit: QuantumCircuit, label: str) -> CompactTerm:
    """Light-cone circuit for one Pauli string, with every untouched wire removed.

    A measured qubit that no surviving gate acts on keeps an explicit identity,
    so downstream partitioning still sees it.
    """
    cone = light_cone(circuit, SparsePauliOp(label))
    support = {qubit for qubit, letter in enumerate(reversed(label)) if letter != "I"}
    touched = {circuit.find_bit(q).index for index in cone.kept for q in circuit.data[index].qubits}
    qubits = tuple(sorted(support | touched))
    position = {qubit: index for index, qubit in enumerate(qubits)}
    compact = QuantumCircuit(len(qubits), name=circuit.name)
    for index in cone.kept:
        instruction = circuit.data[index]
        compact.append(instruction.operation,
                       [position[circuit.find_bit(q).index] for q in instruction.qubits])
    for qubit in sorted(support - touched):
        compact.id(position[qubit])
    letters = ["I"] * len(qubits)
    for qubit in support:
        letters[len(qubits) - 1 - position[qubit]] = label[len(label) - 1 - qubit]
    return CompactTerm(compact, qubits, "".join(letters), cone)


def term_light_cones(circuit: QuantumCircuit, observable: SparsePauliOp) -> list[tuple[str, float, LightCone]]:
    """One light cone per Pauli term; each is no larger than the cone of the sum."""
    return [(label, float(coefficient.real), light_cone(circuit, SparsePauliOp(label)))
            for label, coefficient in observable.to_list()]
