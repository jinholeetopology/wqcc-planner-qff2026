"""Embed six frozen logical circuits in a saved Garnet architecture, entirely offline.

Run from wqcc-planner with .venv/bin/python research/wider/review3/garnet-layout.py.
Use --write to replace the generated JSON with an audit of the local inputs.
"""
import argparse
from collections import Counter
from copy import deepcopy
from hashlib import sha256
import json
import os
from pathlib import Path
import sys

os.environ["RAYON_NUM_THREADS"] = "1"
os.environ["QISKIT_PARALLEL"] = "FALSE"
import numpy as np
import qiskit
from qiskit import QuantumCircuit, transpile
from qiskit.quantum_info import Statevector
from qiskit.transpiler import CouplingMap

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "pilot"))
from paid_rule import get_template, native

ARCHITECTURE = HERE / "garnet-architecture.json"
SCHEDULE = HERE / "iqm-schedule.json"
OUTPUT = HERE / "garnet-layout.json"
TRANSPILE_SEED = 20261129


def digest(data):
    return sha256(data).hexdigest()


def canonical(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()


def graph(architecture):
    operations = architecture["operations"]
    singles = lambda name: {q for (q,) in operations[name]}
    eligible = set(architecture["qubits"]) & singles("prx") & singles("measure")
    # Preserve the snapshot order QB1, QB2, ... for deterministic embedding.
    neighbors = {q: set() for q in architecture["qubits"] if q in eligible}
    for a, b in operations["cz"]:
        if a in eligible and b in eligible:
            neighbors[a].add(b)
            neighbors[b].add(a)
    return neighbors


def find_layout(links, width, neighbors):
    logical = {i: set() for i in range(width)}
    for a, b in links:
        logical[a].add(b)
        logical[b].add(a)
    reachable, frontier = {0}, [0]
    while frontier:
        new = logical[frontier.pop()] - reachable
        reachable.update(new)
        frontier.extend(new)
    if len(reachable) != width:
        raise ValueError("Expected a connected logical interaction graph")
    choices = {}
    occupied = set()

    def extend():
        if len(choices) == width:
            return True
        # First the logical site with the most already-placed neighbors.
        i = max((j for j in logical if j not in choices),
                key=lambda j: (len(logical[j] & choices.keys()), len(logical[j]), -j))
        required = {choices[j] for j in logical[i] if j in choices}
        for qb, adjacent in neighbors.items():
            if qb in occupied or not required <= adjacent or len(adjacent) < len(logical[i]):
                continue
            choices[i] = qb
            occupied.add(qb)
            if extend():
                return True
            del choices[i]
            occupied.remove(qb)
        return False

    if not extend():
        raise ValueError("No routing-free embedding in the eligible CZ graph")
    return [choices[i] for i in range(width)]


def audit_case(case, neighbors):
    width, seed = case["width"], case["seed"]
    spec = deepcopy(get_template())
    spec["kwargs"].update(seed=seed, n_qubits=width, max_width=width, module_size=width//2)
    request = native.case_from_spec(spec, shots=12000).instance
    circuit = request.base.circuit
    _, _, links = native.layout_summaries(request)
    wires = find_layout(links, width, neighbors)
    edges = [[i, j] for i, qb in enumerate(wires) for j, other in enumerate(wires)
             if other in neighbors[qb]]
    assert len(set(wires)) == width and all([i, j] in edges for i, j in links)
    readout = circuit.copy()
    readout.measure_all()
    compiled = transpile(readout, basis_gates=["r", "cz"], coupling_map=CouplingMap(edges),
                         initial_layout=list(range(width)), routing_method="none",
                         seed_transpiler=TRANSPILE_SEED, optimization_level=1, num_processes=1)
    assert compiled.layout.final_index_layout() == list(range(width))
    instructions = []
    measured = {}
    for ins in compiled.data:
        name = ins.operation.name
        positions = [compiled.find_bit(q).index for q in ins.qubits]
        if name == "barrier":
            continue
        if name == "measure":
            i, = positions
            bit = compiled.find_bit(ins.clbits[0]).index
            assert i == bit and bit not in measured
            measured[bit] = wires[i]
            continue
        assert not set(positions).intersection(measured)
        locus = [wires[i] for i in positions]
        if name == "r":
            angle, phase = map(float, ins.operation.params)
            args = {"angle": angle, "phase": phase}
            name = "prx"
        elif name == "cz":
            assert locus[1] in neighbors[locus[0]]
            args = {}
        else:
            raise ValueError(f"Unexpected compiled gate {name}")
        instructions.append({"name": name, "locus": locus, "args": args})
    assert [measured[i] for i in range(width)] == wires
    # Group terminal records in logical wire order. IQM's measure is factorizable.
    instructions.append({"name": "measure", "locus": wires, "args": {"key": "full_z"}})

    # Rebuild from recorded IQM instruction fields with physical indices deliberately
    # independent of logical order. Decode result columns in the final measurement order.
    physical_order = sorted(wires)
    replay = QuantumCircuit(width)
    for ins in instructions[:-1]:
        pos = [physical_order.index(q) for q in ins["locus"]]
        if ins["name"] == "cz":
            replay.cz(*pos)
        else:
            replay.r(ins["args"]["angle"], ins["args"]["phase"], pos[0])
    columns = [physical_order.index(q) for q in instructions[-1]["locus"]]
    physical = Statevector.from_instruction(replay).probabilities()
    bins = range(1 << width)
    p = np.array([physical[sum(((b >> i) & 1) << j for i, j in enumerate(columns))] for b in bins])
    reference = Statevector.from_instruction(circuit).probabilities()
    p_error = float(max(abs(p-reference)))
    terms = [native.z_terms(request.targets[k]) for k in native.NAMES]
    signs = np.array([[sum(weight * (-1)**((b & mask).bit_count()) for weight, mask in group)
                       for b in bins] for group in terms])
    means = signs @ p
    ideal = np.array(case["ideal"])
    target_error = float(max(abs(means - ideal)))
    assert p_error < 1e-12 and target_error < 1e-12
    count = dict(Counter(ins["name"] for ins in instructions))
    return {"width": width, "seed": seed, "logical_to_physical": wires,
            "logical_edges": [list(edge) for edge in sorted(links)],
            "logical_edges_on_device": [[wires[i], wires[j]] for i, j in sorted(links)],
            "endpoint_mask_little_endian": terms[0][0][1],
            "native_counts": count, "program_canonical_sha256": digest(canonical(instructions)),
            "instructions": instructions, "logical_ideal": ideal.tolist(),
            "decoded_native_zero_noise": means.tolist(), "max_probability_error": p_error,
            "max_target_error": target_error}


def run():
    architecture = json.loads(ARCHITECTURE.read_bytes())
    schedule = json.loads(SCHEDULE.read_bytes())
    assert architecture["backend"] == "garnet"
    neighbors = graph(architecture)
    cases = [audit_case(c, neighbors) for c in schedule["cases"]]
    return {"scope": "offline full-width Z circuits only", "backend": architecture["backend"],
            "calibration_set_id": architecture["calibration_set_id"],
            "architecture_sha256": digest(ARCHITECTURE.read_bytes()), "schedule_sha256": digest(SCHEDULE.read_bytes()),
            "snapshot_qubit_count": len(architecture["qubits"]), "prx_and_measure_qubits": list(neighbors),
            "eligible_cz_edges": sum(map(len, neighbors.values()))//2, "qiskit": qiskit.__version__,
            "seed_transpiler": TRANSPILE_SEED, "optimization_level": 1, "routing_method": "none",
            "program_digest_format": "UTF-8 JSON of instructions, sorted keys, separators comma and colon, no newline",
            "cases": cases}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        OUTPUT.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    else:
        previous = json.loads(OUTPUT.read_text())
        # Probabilities/means can vary at machine precision across BLAS installations.
        for old, new in zip(previous["cases"], result["cases"], strict=True):
            for field in ("decoded_native_zero_noise", "max_probability_error", "max_target_error"):
                np.testing.assert_allclose(old.pop(field), new.pop(field), atol=1e-12, rtol=0)
        assert previous == result, "Frozen programs, architecture or manifest differ"
    print(f'{len(result["cases"])} programs passed, native CZ counts '
          f'{[c["native_counts"]["cz"] for c in result["cases"]]}')
