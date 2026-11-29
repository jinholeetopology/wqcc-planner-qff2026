"""Run the fixed, pooled no-pilot cut on the archived six-qubit case in Aer.

The shot ledger and the two estimates use no statevector, model expectations or
stored simulation results. The simulator noise model is used only by the backend.
"""
from __future__ import annotations

import json
from pathlib import Path
from unittest.mock import patch

import numpy as np
from qiskit_aer import AerSimulator

from c2_reuse import LedgerObjective, RESULTS, estimate
from modular_moments import CASE, circuit_key, participant, plan_bundle, engine
from wqcc_planner.benchmark import load_suite


def execute_pooled(request, choices, *, seed):
    def prepare(target, allocation, limits):
        return engine.plan(target, choices[target.metadata["target_name"]], allocation, limits=limits)

    with patch.object(participant, "build_plan", prepare):
        bundle = plan_bundle(request, "participant")

    streams = []
    classes = {}
    targets = []
    for name in request.targets:
        plan = bundle.target_plans[name]
        mapping = []
        for setting in plan.experiments:
            key = circuit_key(setting.circuit, setting.parity_mask)
            if key not in classes:
                classes[key] = len(streams)
                streams.append(setting)
            mapping.append(classes[key])
        targets.append([(plan.constant, ())] +
                       [(c, tuple(mapping[i] for i in ii)) for c, ii in plan.products])

    if not streams:
        return dict(physical_shots=0, classes=0,
                    estimates={n:float(terms[0][0]) for n,terms in zip(request.targets,targets)})

    degree = max((word.count(g) for terms in targets for _,word in terms for g in word), default=0)
    objective = LedgerObjective.symmetric_prior(targets, len(streams))
    ledger, certificate = objective.solve(request.base.shots, floor=max(2,degree))
    simulator = AerSimulator(method="density_matrix",
                             noise_model=engine._noise_model(request.base.hardware,request.base.max_width),
                             max_parallel_threads=1)
    positives = []
    class_seeds = np.random.SeedSequence(seed).spawn(len(streams))
    for setting, count, class_seed in zip(streams, ledger, class_seeds, strict=True):
        result = simulator.run(setting.circuit, shots=int(count),
                               seed_simulator=int(class_seed.generate_state(1)[0])).result()
        if not result.success:
            raise RuntimeError(result.status)
        counts = result.get_counts().int_outcomes()
        assert sum(counts.values()) == count
        positives.append(sum(n for bits,n in counts.items()
                             if ((bits & setting.parity_mask).bit_count()%2) == 0))
    estimates = estimate(targets, positives, ledger)
    return dict(physical_shots=int(sum(ledger)), classes=len(streams), certificate=certificate,
                estimates=dict(zip(request.targets,estimates,strict=True)), seed=seed,
                ledger=ledger.tolist(), positive_parities=positives)


if __name__=="__main__":
    case=next(c for c in load_suite(RESULTS/"validation/suite/manifest.json") if c.case_id==CASE)
    result=execute_pooled(case.instance,{"primary":"structured_cut","magnetization_z":"direct"},seed=814300)
    assert result["physical_shots"]==12000 and result["classes"]==161
    Path(__file__).with_name("c2-execution.json").write_text(json.dumps(result,indent=2)+"\n")
    print(result["physical_shots"], result["estimates"])
