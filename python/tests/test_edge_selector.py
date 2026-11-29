"""Regression checks for physical wire indexing, shot weights and tied policies."""
import unittest

from qiskit import QuantumCircuit, transpile
from qiskit.quantum_info import SparsePauliOp

from wqcc_planner import participant
from wqcc_planner.engine import ExecutionPlan, Experiment, InfeasiblePlan
from wqcc_planner.instances import HardwareProfile, Instance


def sample_plan(strategy, experiments):
    records = [
        Experiment(circuit, 0, index, 0, 1.0, 1, shots)
        for index, (circuit, shots) in enumerate(experiments)
    ]
    return ExecutionPlan("mapping_check", strategy, "test", "coefficient", records,
                         [], [], 0.0, {"maximum_qpd_overhead": 1.0})


class TestEdgeSelector(unittest.TestCase):
    def setUp(self):
        self.hardware = HardwareProfile("synthetic", "line", 0, 0.04, 0)
        self.instance = Instance("mapping_check", QuantumCircuit(4),
                                 SparsePauliOp("IIIZ"), 4, 100, self.hardware, 1, "test")
        original = QuantumCircuit(2)
        original.cx(0, 1)
        self.high_edge = transpile(
            original, coupling_map=self.hardware.edges(4), initial_layout=[2, 3],
            basis_gates=["cx", "rz", "sx", "x"], optimization_level=0)
        self.low_edge = QuantumCircuit(4)
        self.low_edge.cx(1, 0)

    def test_compiled_wires_and_shot_weights(self):
        mixed = sample_plan("auto_cut", [(self.high_edge, 25), (self.low_edge, 75)])
        self.assertEqual(participant.physical_cx_load(mixed), {(2, 3): 25, (1, 0): 75})
        edge = participant.proxy_components(self.instance, mixed, edge_resolved=True)
        average = participant.proxy_components(self.instance, mixed, edge_resolved=False)
        calibrated = participant.calibrated_mean_components(self.instance, mixed)
        self.assertAlmostEqual(edge["noise_proxy"], (0.25 * 0.06 + 0.75 * 0.044) ** 2)
        self.assertAlmostEqual(average["noise_proxy"], 0.04 ** 2)
        self.assertAlmostEqual(calibrated["noise_proxy"], 0.052 ** 2)
        for score in (edge, average, calibrated):
            self.assertAlmostEqual(score["sampling_proxy"], 0.01)
            self.assertAlmostEqual(score["proxy_score"], 0.01 + score["noise_proxy"])

    def test_location_changes_choice_with_identical_gate_counts(self):
        direct = sample_plan("direct", [(self.high_edge, 100)])
        cut = sample_plan("structured_cut", [(self.low_edge, 100)])
        candidates = [cut, direct]
        for control in (participant.select_starter, participant.select_average,
                        participant.select_calibrated_mean):
            self.assertIs(control(self.instance, candidates), direct)
        self.assertIs(participant.select_candidate(self.instance, candidates), cut)

    def test_empty_candidate_pool(self):
        for policy in (participant.select_starter, participant.select_average,
                       participant.select_calibrated_mean, participant.select_candidate):
            with self.assertRaises(InfeasiblePlan):
                policy(self.instance, [])


if __name__ == "__main__":
    unittest.main()
