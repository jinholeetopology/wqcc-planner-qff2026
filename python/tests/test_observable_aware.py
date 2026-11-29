"""Light-cone reduction, structural folding and pooled plans keep the estimand unchanged."""
import unittest
from unittest.mock import patch

import numpy as np
from qiskit import QuantumCircuit
from qiskit.quantum_info import SparsePauliOp, Statevector

from wqcc_planner import engine, lightcone, observable_aware, participant, pruning
from wqcc_planner.bundle import MultiObservableInstance, execute_bundle, plan_bundle
from wqcc_planner.instances import make_instance, pauli_label


def ideal(circuit, observable):
    return float(Statevector.from_instruction(circuit).expectation_value(observable).real)


def structured(instance, allocation, *, limits=None):
    """Deterministic stand-in for the participant policy that needs no worker process."""
    return engine.plan(instance, "structured_cut", allocation, limits=limits)


class TestLightCone(unittest.TestCase):
    def test_reduction_never_changes_the_expectation(self):
        rng = np.random.default_rng(11)
        for family in ("modular", "qaoa", "spin", "variational", "product"):
            for version in (1, 2):
                for _ in range(6):
                    n = int(rng.integers(3, 8))
                    instance = make_instance(family, n_qubits=n, seed=int(rng.integers(1, 2**31)),
                                             max_width=n, layers=int(rng.integers(1, 4)),
                                             generator_version=version)
                    probes = [instance.observable]
                    probes += [SparsePauliOp(label) for label, _ in instance.observable.to_list()[:3]]
                    probes.append(SparsePauliOp(pauli_label(n, {int(rng.integers(n)): "XYZ"[int(rng.integers(3))]})))
                    for observable in probes:
                        reduced, _ = lightcone.reduce_circuit(instance.circuit, observable)
                        self.assertAlmostEqual(ideal(instance.circuit, observable),
                                               ideal(reduced, observable), places=10)

    def test_gates_the_observable_commutes_with_are_dropped(self):
        circuit = QuantumCircuit(4)
        for qubit in range(4):
            circuit.ry(0.3 + 0.1 * qubit, qubit)
        circuit.cx(0, 1)        # Z on the control commutes with CX
        circuit.crz(0.4, 0, 2)  # diagonal, commutes with Z on either qubit
        circuit.cx(3, 0)        # Z on the target does not commute
        cone = lightcone.light_cone(circuit, SparsePauliOp("IIIZ"))
        kept = [circuit.data[index].operation.name for index in cone.kept]
        self.assertEqual(kept, ["ry", "ry", "cx"])
        self.assertEqual((cone.multi_qubit_gates, cone.multi_qubit_gates_kept), (3, 1))
        self.assertEqual(cone.input_support, (0, 3))
        self.assertTrue(cone.removes_entangling_gate)

    def test_final_rotation_brings_earlier_gates_back_into_the_cone(self):
        circuit = QuantumCircuit(2)
        circuit.ry(0.5, 0)
        circuit.ry(0.7, 1)
        circuit.cx(0, 1)
        self.assertEqual(lightcone.light_cone(circuit, SparsePauliOp("IZ")).multi_qubit_gates_kept, 0)
        circuit.rx(0.3, 0)
        self.assertEqual(lightcone.light_cone(circuit, SparsePauliOp("IZ")).multi_qubit_gates_kept, 1)

    def test_compact_term_matches_the_full_circuit(self):
        instance = make_instance("modular", n_qubits=8, seed=487008151, max_width=8,
                                 generator_version=2, module_size=4, disorder=0.4)
        for label, _ in instance.observable.to_list() + [(pauli_label(8, {q: "Z"}), 1) for q in range(8)]:
            term = lightcone.compact_term(instance.circuit, label)
            self.assertLessEqual(term.circuit.num_qubits, 8)
            self.assertEqual(len(term.label), term.circuit.num_qubits)
            self.assertAlmostEqual(ideal(instance.circuit, SparsePauliOp(label)),
                                   ideal(term.circuit, SparsePauliOp(term.label)), places=10)

    def test_measurements_are_rejected(self):
        circuit = QuantumCircuit(1, 1)
        circuit.measure(0, 0)
        with self.assertRaises(ValueError):
            lightcone.light_cone(circuit, SparsePauliOp("Z"))


class TestFolding(unittest.TestCase):
    def test_parity_without_a_measured_bit_is_constant(self):
        circuit = QuantumCircuit(2, 2)
        circuit.h(0)
        circuit.measure(0, 0)
        self.assertTrue(pruning.is_structural_constant(circuit, 0b10))
        self.assertTrue(pruning.is_structural_constant(circuit, 0))
        self.assertFalse(pruning.is_structural_constant(circuit, 0b01))
        self.assertFalse(pruning.is_structural_constant(circuit, 0b11))

    def test_constants_merge_and_cancel_monomials(self):
        target = [(0.25, (0, 4, 2)), (-0.25, (0, 5, 2)), (0.5, (1, 4, 3)), (0.1, (4, 5)), (0.2, ())]
        folded = pruning.fold([target], constant=[4, 5], streams=6)
        self.assertEqual(folded.targets[0], ((0.30000000000000004, ()), (0.5, (1, 3))))
        self.assertEqual((folded.constant, folded.live, folded.dead), ((4, 5), (1, 3), (0, 2)))
        self.assertEqual(folded.slope(1), 0.5)
        self.assertEqual(folded.slope(0), 0.0)
        compact, live = folded.compact()
        self.assertEqual((compact, live), ([[(0.30000000000000004, ()), (0.5, (0, 1))]], [1, 3]))

    def test_folding_keeps_the_polynomial(self):
        rng = np.random.default_rng(3)
        target = [(float(rng.normal()), tuple(int(s) for s in rng.integers(0, 8, size=int(rng.integers(1, 4)))))
                  for _ in range(40)]
        means = rng.uniform(-1, 1, 8)
        means[[2, 5]] = 1.0
        value = lambda terms: sum(c * np.prod([means[s] for s in word]) for c, word in terms)
        folded = pruning.fold([target], constant=[2, 5], streams=8)
        self.assertAlmostEqual(value(target), value(folded.targets[0]), places=12)


class TestPooledPlans(unittest.TestCase):
    def setUp(self):
        # Contiguous pairs cut two controlled rotations; the middle pair carries no observable.
        self.instance = make_instance("modular", n_qubits=6, seed=17, max_width=6, shots=12000, noise="mild")

    def test_pooled_plan_is_the_same_estimator_with_fewer_experiments(self):
        plan = engine.plan(self.instance, "structured_cut", "coefficient")
        pooled = pruning.pool_plan(plan, budget=self.instance.shots)
        info = pooled.metadata["pooling"]
        self.assertLess(info["experiments_after"], info["experiments_before"])
        self.assertGreater(info["measurement_free"], 0)
        self.assertEqual(sum(e.shots for e in pooled.experiments), self.instance.shots)
        for experiment in pooled.experiments:
            if pruning.is_structural_constant(experiment.circuit, experiment.parity_mask):
                self.assertEqual((experiment.weight, experiment.shots), (0.0, 2))
        # The official executor recomputes the value with Qiskit's own reconstruction.
        result = engine.execute(self.instance, pooled, seed=5)
        self.assertTrue(result["qiskit_reconstruction_agrees"])
        self.assertEqual(result["physical_shots"], self.instance.shots)
        # Folding is an identity on the data: evaluate both recipes on the measured means.
        means = [record["mean"] for record in result["experiments"]]
        folded = pruning.simplify(pooled.experiments,
                                  [[(c, tuple(indices)) for c, indices in pooled.products]])
        value = pooled.constant + sum(c * np.prod([means[i] for i in word]) for c, word in folded.targets[0])
        self.assertAlmostEqual(value, result["estimate"], places=10)
        for index in folded.constant:
            self.assertEqual(means[index], 1.0)

    def test_noise_free_plans_recover_the_ideal_value(self):
        clean = make_instance("modular", n_qubits=6, seed=17, max_width=6, shots=200000, noise="ideal")
        reference = ideal(clean.circuit, clean.observable)
        for light_cone in (False, True):
            plan = observable_aware.build_plan(clean, base_builder=structured, light_cone=light_cone)
            result = engine.execute(clean, plan, seed=9)
            self.assertTrue(result["qiskit_reconstruction_agrees"])
            self.assertLess(abs(result["estimate"] - reference), 0.02)

    def test_light_cone_makes_a_wide_circuit_fit_a_narrow_device(self):
        # The endpoint sees five of the eight qubits, so its light cone fits where the circuit does not.
        narrow = make_instance("modular", n_qubits=8, seed=487008151, max_width=5, shots=12000,
                               generator_version=2, module_size=4, disorder=0.4, noise="ideal")
        with self.assertRaises(engine.InfeasiblePlan):
            engine.plan(narrow, "direct")
        direct = lambda instance, allocation, *, limits=None: engine.plan(instance, "direct", allocation, limits=limits)
        plan = observable_aware.build_plan(narrow, base_builder=direct)
        self.assertEqual(plan.metadata["gate_cuts"], 0)
        self.assertLessEqual(max(e.circuit.num_qubits for e in plan.experiments), 5)
        result = engine.execute(narrow, plan, seed=4)
        self.assertLess(abs(result["estimate"] - ideal(narrow.circuit, narrow.observable)), 0.03)

    def test_bundle_pipeline_accepts_the_opt_in_planner(self):
        n = self.instance.circuit.num_qubits
        bundle_instance = MultiObservableInstance(self.instance, {
            "primary": self.instance.observable,
            "magnetization_z": SparsePauliOp.from_list([(pauli_label(n, {q: "Z"}), 1 / n) for q in range(n)])})

        def opt_in(target, allocation, *, limits=None):
            return observable_aware.build_plan(target, allocation, limits=limits, base_builder=structured)

        with patch.object(participant, "build_plan", opt_in):
            bundle = plan_bundle(bundle_instance, "participant")
        self.assertEqual(bundle.summary()["physical_shots"], self.instance.shots)
        measured = execute_bundle(bundle_instance, bundle, seed=3)
        self.assertTrue(measured["qiskit_reconstruction_agrees"])
        self.assertLessEqual(measured["physical_shots"], self.instance.shots)


if __name__ == "__main__":
    unittest.main()
