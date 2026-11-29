"""Verify the full-register channel against direct bitstring enumeration and replay invariants."""
from itertools import product
import json
from math import isclose
from pathlib import Path

import numpy as np
from qiskit import QuantumCircuit

from scenarios import adjoint_moment


def check_channel(width, permutation, gamma):
    circuit = QuantumCircuit(width, width)
    for physical, classical in enumerate(permutation):
        circuit.measure(physical, classical)

    grid = np.arange(1 << width)
    weights = np.random.default_rng(1100 + width).dirichlet(np.ones(len(grid)))
    transformed = []
    for record in grid:
        physical_bits = [(record >> bit) & 1 for bit in permutation]
        mixed = [value ^ physical_bits[(wire + 1) % width]
                 for wire, value in enumerate(physical_bits)]
        transformed.append(sum(value << bit for value, bit in zip(mixed, permutation)))
    distribution = (1 - gamma) * weights + gamma * np.bincount(
        transformed, weights=weights, minlength=len(weights))
    signs = np.array([(-1) ** int(i).bit_count() for i in grid])
    def character(mask):
        return signs[grid & mask]

    model = adjoint_moment(circuit, lambda mask: weights @ character(mask), width, gamma)
    return max(abs(model(mask) - distribution @ character(mask)) for mask in grid)


def main():
    errors = []
    for width, gamma in product((6, 8), (0., .04, 1.)):
        for order in (range(width), np.random.default_rng(width).permutation(width)):
            errors.append(check_channel(width, order, gamma))
    assert max(errors) < 1e-12
    path = Path(__file__).with_name('scenarios.json')
    data = json.loads(path.read_text())
    assert len(data['rows']) == 72
    assert data['reference_discrepancy'] < 1e-12
    for row in data['rows']:
        for estimates in row['blocks'].values():
            if not row['feasible']:
                assert estimates['direct'] == estimates['joint'] == estimates['separate'] == estimates['mix']
            if row['width'] == 8:
                assert estimates['mix'] == estimates['joint']
    for key, by_channel in data['summary'].items():
        family, width = key.split('-')
        cohort = [r for r in data['rows'] if r['family'] == family and r['width'] == int(width)]
        for channel, summary in by_channel.items():
            for metric, expected in summary.items():
                observed = sum(r['blocks'][channel][metric] for r in cohort) / len(cohort)
                assert isclose(observed, expected, rel_tol=1e-14, abs_tol=1e-15)
    print(f'Passed 12 exhaustive mask checks and all 72 transfer cases. Maximum mask error {max(errors):.2e}.')


if __name__ == '__main__':
    main()
