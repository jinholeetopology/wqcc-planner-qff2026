"""Regression checks for joint selection, including a frozen independent score replay."""
from dataclasses import replace
import json
import unittest

from joint_selector import (ROOT, InfeasiblePlan, MultiObservableInstance, execute_bundle,
                           load_suite, plan_joint_bundle)
from qiskit.quantum_info import SparsePauliOp
from followup import case_from_spec, fresh_profiles, specs


class JointSelectorTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cases=load_suite(ROOT/'benchmark/results/validation/suite/manifest.json')
        cls.cases={c.case_id:c.instance for c in cases}

    def test_constants_and_global_minimum(self):
        base=self.cases['validation-product-zero'].base
        observer=SparsePauliOp.from_list([('IIIIIZ',1)])
        constant=SparsePauliOp.from_list([('IIIIII',0.75)])
        for targets,charged in [({'known':constant},0),({'known':constant,'active':observer},12000)]:
            case=MultiObservableInstance(base,targets)
            result=plan_joint_bundle(case)
            run=execute_bundle(case,result,seed=12)
            self.assertEqual(run['physical_shots'],charged)
            self.assertEqual(run['targets']['known']['physical_shots'],0)
            self.assertEqual(run['targets']['known']['estimate'],0.75)
        case=MultiObservableInstance(replace(base,shots=2),{'a':observer,'b':observer})
        with self.assertRaises(InfeasiblePlan):
            plan_joint_bundle(case)

    def test_width_constraint(self):
        case=self.cases['validation-modular-width-constrained-0']
        result=plan_joint_bundle(case)
        summary=result.summary()
        self.assertLessEqual(summary['maximum_experiment_width'],case.base.max_width)
        self.assertEqual(summary['physical_shots'],case.base.shots)
        self.assertTrue(all(t.strategy!='direct' for t in result.target_plans.values()))

    def test_frozen_variational_hotspot_switch(self):
        spec=next(s for s in specs() if s['case_id']=='fresh-variational-0')
        case=case_from_spec(spec,shots=12000).instance
        frozen=json.loads((ROOT/'benchmark/results/followup/fresh-variational-0.json').read_text())
        for label,rates in fresh_profiles(case.base.hardware).items():
            block=frozen['profiles'][label]
            expected=block['selected']['joint_envelope_edge']
            record=next(p for p in block['pairs'] if '|'.join(p['choices'])==expected)
            result=plan_joint_bundle(case,edge_rates=rates)
            self.assertEqual('|'.join(p.strategy for p in result.target_plans.values()),expected)
            self.assertAlmostEqual(result.metadata['proxy_score'],record['scores']['joint_envelope_edge'])
            self.assertEqual([p.metadata['allocated_target_shots'] for p in result.target_plans.values()],
                             [p['n'] for p in record['parts']])


if __name__=='__main__':
    unittest.main()
