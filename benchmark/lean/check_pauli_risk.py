"""Cross-check Clifford attenuation against Aer density matrices at fixed edge rates."""
from itertools import product
import math

from qiskit import QuantumCircuit
from qiskit.quantum_info import DensityMatrix, Pauli, Statevector
from qiskit_aer import AerSimulator
from qiskit_aer.noise import NoiseModel, depolarizing_error


# Three adjacent bidirectional physical links from the synthetic WQCC line.
EDGE_RATES = {(a, b): 0.04 * (1 + 0.1 * (a + b))
              for a in range(4) for b in range(4) if abs(a-b) == 1}
SHOTS = 12000
OBSERVABLES = ["".join(s) for s in product("IXYZ", repeat=4)]


def layout_circuit(signal, spectator):
    """Fixed physical schedules. The second qubit of the signal pair is read out."""
    circuit = QuantumCircuit(4)
    circuit.cx(*signal)
    circuit.h(spectator[0])
    circuit.cx(*spectator)
    circuit.s(spectator[1])
    circuit.cx(*spectator)
    circuit.h(spectator[0])
    return circuit


def attenuation(circuit, pauli):
    """Pauli support under backward conjugation; the ideal mean supplies the sign."""
    x, z = pauli.x.copy(), pauli.z.copy()
    factor = 1.0
    for step in reversed(circuit.data):
        qubits = tuple(circuit.find_bit(q).index for q in step.qubits)
        gate = step.operation.name
        if gate == 'cx':
            c, t = qubits
            if x[c] or x[t] or z[c] or z[t]:
                factor *= 1 - EDGE_RATES[qubits]
            x[t] ^= x[c]
            z[c] ^= z[t]
        elif gate == 'h':
            i, = qubits
            x[i], z[i] = z[i], x[i]
        elif gate == 's':
            i, = qubits
            z[i] ^= x[i]
        else:
            raise ValueError(f'Unsupported gate {gate}')
    return factor


def main():
    noise = NoiseModel()
    for edge, rate in EDGE_RATES.items():
        noise.add_quantum_error(depolarizing_error(rate, 2), 'cx', list(edge))
    backend = AerSimulator(method='density_matrix', noise_model=noise)
    largest_error = 0.0
    rows = []
    for name, signal, spectator in [('A', (2, 3), (0, 1)), ('B', (0, 1), (2, 3))]:
        circuit = layout_circuit(signal, spectator)
        ideal = Statevector.from_instruction(circuit)
        sim = circuit.copy()
        sim.save_density_matrix()
        noisy = DensityMatrix(backend.run(sim, shots=None).result().data(0)['density_matrix'])
        for label in OBSERVABLES:
            pauli = Pauli(label)
            actual = noisy.expectation_value(pauli).real
            expected = ideal.expectation_value(pauli).real * attenuation(circuit, pauli)
            largest_error = max(largest_error, abs(actual-expected))

        chosen = ['I'] * 4
        chosen[3-signal[1]] = 'Z'
        mean = noisy.expectation_value(Pauli(''.join(chosen))).real
        risk = (mean-1)**2 + (1-mean**2)/SHOTS
        exposure = EDGE_RATES[signal] + 2*EDGE_RATES[spectator]
        proxy = 1/SHOTS + exposure**2
        rows.append((proxy, risk))
        print(f'{name}: exposure={exposure:.3f}  proxy={proxy:.9f}  '
              f'noisy mean={mean:.8f}  MSE={risk:.10f}  RMSE={math.sqrt(risk):.8f}')
    print(f'{2*len(OBSERVABLES)} exact-state comparisons, '
          f'maximum absolute expectation error {largest_error:.3g}')
    assert largest_error < 1e-12
    assert rows[0][0] < rows[1][0] and rows[0][1] > rows[1][1]


if __name__ == '__main__':
    main()
