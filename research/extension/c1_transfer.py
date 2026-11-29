"""Prospective six-qubit fixed-pool stress test; run with the WQCC interpreter."""
from c1_pauli import (HERE, ROOT, SHOTS, LIMITS, allocate_shots, case_from_spec, circuit_key,
                      parity_mean, rank_compiled, target_risk, unique_settings)
from followup import engine, InfeasiblePlan
from qiskit.quantum_info import Statevector
from math import fsum, sqrt
from time import perf_counter
import json


DESIGN = dict(cap=32, shots=SHOTS, seeds=list(range(921404,921410)),
              families=['modular']*4+['spin']*2, width=6, max_width=6,
              layers=1, graph='modular', module_size=3, relabel=True,
              hardware=dict(name='six-qubit-transfer',topology='ring',one_qubit_error=.0008,
                            two_qubit_error=.015,readout_error=.006),
              pool=[['direct','direct'],['structured_cut','direct']],
              comparison='minimize mean upper risk with original coefficient layout; include every failed candidate')


def case_record(seed,family):
    spec=dict(case_id=f'{family}-{seed}',split='validation',stratum=family,
              kwargs=dict(seed=seed, family=family, generator_version=2, n_qubits=6,
                          max_width=6, layers=1, graph='modular', module_size=3,
                          weighted=True, relabel=True,disorder=.4,coupling_strength=1.,
                          hardware=DESIGN['hardware']))
    request=case_from_spec(spec,shots=SHOTS).instance
    names=list(request.targets)
    pools=[]
    failures={}
    for n,strategies in zip(names,(('direct','structured_cut'),('direct',))):
        pool=[]
        for s in strategies:
            try:
                plan=engine.plan(request.target_instance(n),s,'coefficient',limits=LIMITS)
            except InfeasiblePlan as exc:
                failures[n+'/'+s]=str(exc)
                continue
            pool.append({'plan':plan})
        pools.append(pool)
    raw=unique_settings(pools)
    combinations=[]
    pairs=[]
    for c in pools[0]:
        plans=[c['plan'],pools[1][0]['plan']]
        choice=tuple(p.strategy for p in plans)
        settings=[e for p in plans for e in p.experiments]
        if len(settings)>LIMITS.max_experiments or 2*len(settings)>SHOTS:
            failures['|'.join(choice)]='bundle exceeds global cap or floor'
            continue
        ledger=allocate_shots([e.weight for e in settings],SHOTS,LIMITS.min_shots_per_experiment)
        counts=[]; pos=0; parts=[]
        for p in plans:
            ns=ledger[pos:pos+len(p.experiments)]
            pos+=len(ns); counts.append(ns)
            parts.append(dict(settings=len(ns),
                              envelope=fsum(c*c/min(ns[j] for j in ii) for c,ii in p.products)))
        combinations.append(dict(choices=choice,parts=parts)); pairs.append((choice, plans, counts))
    rates={tuple(e): request.base.hardware.two_qubit_error*(1+.1*sum(e))
           for e in request.base.hardware.edges(6)}
    began=perf_counter()
    winner,rows,shifts=rank_compiled(pools,raw,combinations,request.base.hardware,rates,32)
    seconds=perf_counter()-began
    # The following state and density matrices are never available to rank_compiled.
    state=Statevector.from_instruction(request.base.circuit)
    ys=[float(state.expectation_value(request.targets[n]).real) for n in names]
    mu={k:parity_mean(e.circuit,e.parity_mask,request.base.hardware) for k,e in raw.items()}
    for choice,ps,ns in pairs:
        targets=[]
        for p,counts,y in zip(ps,ns,ys):
            means=[mu[circuit_key(e.circuit,e.parity_mask)] for e in p.experiments]
            targets.append(target_risk(p,means,y,counts))
        vals=rows['|'.join(choice)]
        actual=fsum(t['mse'] for t in targets)/len(targets)
        assert vals['lower']-5e-10<=actual<=vals['upper']+5e-10
        for t,(l,u) in zip(targets,vals['bias']):
            assert l-5e-10<=t['bias']<=u+5e-10
        vals.update(actual=actual,targets=targets)
    widths=sorted(u-l for l,u in shifts.values())
    return dict(case_id=spec['case_id'],winner='|'.join(winner),unique_settings=len(raw),pairs=rows,
                failed=failures,certification_wall_seconds=seconds,median_interval_width=widths[len(widths)//2],
                max_interval_width=max(widths))


if __name__=='__main__':
    lock=HERE/'c1_transfer_design.json'
    design=json.dumps(DESIGN,indent=2)
    if lock.exists() and lock.read_text()!=design:
        raise RuntimeError('Design changed')
    lock.write_text(design)
    records=[]
    for seed,family in zip(DESIGN['seeds'],DESIGN['families']):
        print(seed,family,flush=True)
        records.append(case_record(seed,family))
    out=dict(design=DESIGN,records=records)
    for mode in ('winner','direct'):
        out[mode+'_root_risk']=sqrt(fsum(r['pairs'][r['winner'] if mode=='winner' else 'direct|direct']['actual']
                                         for r in records)/len(records))
    (HERE/'c1_transfer.json').write_text(json.dumps(out,indent=2))
    print(out['winner_root_risk'],out['direct_root_risk'],flush=True)
