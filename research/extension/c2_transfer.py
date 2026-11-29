"""Apply the frozen physical-class cut estimator to four fresh six-qubit instances."""
from copy import deepcopy
import hashlib
import json
from pathlib import Path
from unittest.mock import patch

import numpy as np

from c2_reuse import LedgerObjective, Population, RESULTS
from modular_moments import (IDEAL, circuit_key, grouped_readout, official_moments, parity_mean,
                             participant, plan_bundle, engine)
from qiskit.quantum_info import Statevector
from wqcc_planner.benchmark import case_from_spec

HERE=Path(__file__).resolve().parent
DESIGN=HERE/"c2-holdout-design.json"


def case_result(template, seed, budget):
    spec=deepcopy(template)
    spec["kwargs"]["seed"]=seed
    spec["case_id"]=f"extension-modular-{seed}"
    request=case_from_spec(spec,shots=budget).instance
    names=list(request.targets)
    choice={"primary":"structured_cut","magnetization_z":"direct"}
    def build(target, allocation, limits):
        return engine.plan(target,choice[target.metadata["target_name"]],allocation,limits=limits)
    try:
        with patch.object(participant,"build_plan",build):
            bundle=plan_bundle(request,"participant")
    except engine.InfeasiblePlan as exc:
        bundle=None
        failure=str(exc)
    if bundle is not None:
        keys={}; streams=[]; targets=[]; nrows=0
        for name in names:
            plan=bundle.target_plans[name]
            mapping=[]
            for e in plan.experiments:
                k=circuit_key(e.circuit,e.parity_mask)
                if k not in keys:
                    keys[k]=len(streams)
                    streams.append(e)
                mapping.append(keys[k])
            targets.append([(plan.constant,())]+[(c,tuple(mapping[i] for i in ii))
                                                  for c,ii in plan.products])
            nrows+=len(mapping)
        multiplicity=max(max([w.count(g) for g in w] or [0]) for terms in targets for c,w in terms)
        obj=LedgerObjective.symmetric_prior(targets,len(streams))
        ledger,cert=obj.solve(budget, floor=max(2,multiplicity))
        assert sum(ledger)==budget
    # Evaluation starts only after the cut estimator and its ledger are fixed.
    ideal_state=Statevector.from_instruction(request.base.circuit)
    truth={n:float(ideal_state.expectation_value(o).real) for n,o in request.targets.items()}
    direct=official_moments(request,dict.fromkeys(names,"direct"),truth,{})
    common=grouped_readout(request,truth,direct)
    shared_mse=float(np.mean([v["mse"] for v in common["shared"].values()]))
    result={"seed":seed,"direct_shared_mse":shared_mse}
    if bundle is None:
        return dict(result,cut_feasible=False,reason=failure,with_fallback_mse=shared_mse)
    def means(profile):
        return np.array([parity_mean(e.circuit,e.parity_mask,profile) for e in streams])
    def eval_poly(mu):
        return np.array([sum(c*np.prod(mu[list(w)]) for c,w in v) for v in targets])
    assert np.max(np.abs(eval_poly(means(IDEAL))-list(truth.values())))<1e-9
    noisy=means(request.base.hardware)
    var=np.diag(Population(targets,noisy).covariance(ledger))
    bias=eval_poly(noisy)-list(truth.values())
    mse=float(np.mean(var+bias*bias))
    return dict(result,cut_feasible=True,cut_mse=mse,with_fallback_mse=mse,
                rows=nrows,classes=len(streams),max_multiplicity=multiplicity,
                bias=bias.tolist(),variance=var.tolist(),ledger=ledger.tolist(),certificate=cert)


if __name__=="__main__":
    config=json.loads(DESIGN.read_text())
    suite=json.loads((RESULTS/"validation/suite/manifest.json").read_text())
    template=next(s for s in suite['provenance']['specifications'] if s['case_id']==config['template'])
    rows=[]
    for seed in config['seeds']:
        rows.append(case_result(template,seed,config['shots']))
        print({k:v for k,v in rows[-1].items() if k not in ['ledger','certificate']},flush=True)
    mses=lambda records,name:float(np.mean([r[name] for r in records])) if records else None
    feasible=[r for r in rows if r['cut_feasible']]
    result=dict(design_sha256=hashlib.sha256(DESIGN.read_bytes()).hexdigest(),cases=rows,
                feasible=len(feasible),total=len(rows),fallback_mse=mses(rows,'with_fallback_mse'),
                direct_shared_mse=mses(rows,'direct_shared_mse'),cut_feasible_mse=mses(feasible,'cut_mse'),
                direct_feasible_mse=mses(feasible,'direct_shared_mse'))
    (HERE/"c2-holdout.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
