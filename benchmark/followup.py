"""Fresh fixed-budget comparison of target-local and joint WQCC selectors.

Run from wqcc-planner: .venv/bin/python benchmark/followup.py --output benchmark/results/followup
The archived six-qubit diagnostic reuses only the published plans' measurements,
and is kept separate from the eight new four-qubit circuits.
"""
from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import replace
from itertools import product
from math import fsum, prod, sqrt
import json
import os
from pathlib import Path
import sys
from unittest.mock import patch

for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[var] = "1"
os.environ["QISKIT_PARALLEL"] = "FALSE"
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))

import numpy as np
from qiskit.quantum_info import Statevector
from qiskit_aer.noise import depolarizing_error
from wqcc_planner import engine, participant
from wqcc_planner.benchmark import case_from_spec, environment, file_hash, load_suite, write_json
from wqcc_planner.bundle import execute_bundle, plan_bundle
from wqcc_planner.engine import InfeasiblePlan, Limits
from wqcc_planner.statistics import allocate_shots

SHOTS = 12000
REPEATS = 5
MEASUREMENT_SEED = 792141
FAMILIES = ('qaoa', 'spin', 'variational', 'modular')
STRATEGIES = ('direct', 'auto_cut', 'structured_cut')
METHODS = ('starter', 'local_mean', 'local_edge', 'joint_width_mean', 'joint_width_edge',
           'joint_envelope_mean', 'joint_envelope_edge')
LIMITS = Limits()
BASE_MODEL = engine._noise_model


def specs():
    for f, family in enumerate(FAMILIES):
        for draw in range(2):
            yield dict(case_id=f"fresh-{family}-{draw}", split="validation", stratum=family,
                       kwargs=dict(family=family, generator_version=2, n_qubits=4, max_width=4,
                                   layers=1, graph='modular', module_size=2, weighted=True,
                                   relabel=False, seed=679321+10*f+draw, disorder=0.4,
                                   coupling_strength=1.0, hardware=dict(name='matched-hotspot',
                                   topology='line', one_qubit_error=0.0005, readout_error=0.005,
                                   two_qubit_error=(0.056+2*0.003)/3)))


def fresh_profiles(hardware):
    edges = [tuple(e) for e in hardware.edges(4)]
    return {name: {e: (0.056 if tuple(sorted(e)) == hot else 0.003) for e in edges}
            for name, hot in [('left', (0, 1)), ('center', (1, 2))]}


def noise_model(rates):
    def model(profile, width):
        base = BASE_MODEL(replace(profile, two_qubit_error=0), width)
        assert set(rates) == {tuple(e) for e in profile.edges(width)}
        for edge, rate in rates.items():
            if rate:
                base.add_quantum_error(depolarizing_error(rate, 2), 'cx', list(edge))
        return base
    return model


def pool_for(instance):
    pools = []
    for name in instance.targets:
        candidates = []
        for strategy in STRATEGIES:
            try:
                p = engine.plan(instance.target_instance(name), strategy, 'coefficient', limits=LIMITS)
            except InfeasiblePlan:
                continue
            loads = []
            for e in p.experiments:
                loads.append(Counter(tuple(e.circuit.find_bit(q).index for q in ins.qubits)
                                     for ins in e.circuit.data if ins.operation.name=='cx'))
            indices = [i for _, group in p.products for i in group]
            assert sorted(indices)==list(range(len(p.experiments))), "envelope assumes disjoint parity sets"
            assert p.experiments, "follow-up uses two active, nonconstant targets"
            summary = p.summary()
            candidates.append(dict(plan=p, loads=loads, bounds=p.products,
                              overhead=summary['maximum_qpd_overhead'],
                              depth=summary['maximum_two_qubit_depth']))
        if not candidates:
            raise InfeasiblePlan(f'empty candidate pool for {name}')
        pools.append(candidates)
    return pools


def exposure(shot_counts, cx_loads, rates):
    return fsum(n*fsum(count*rates[edge] for edge,count in loads.items())
                for n,loads in zip(shot_counts,cx_loads,strict=True))/sum(shot_counts)


def score_pair(candidates, counts, rates, mean_rates):
    parts=[]
    start=0
    for c in candidates:
        n=counts[start:start+len(c['loads'])]
        start+=len(n)
        envelope=fsum(coeff**2/min(n[e] for e in idx) for coeff,idx in c['bounds'])
        width=c['overhead']/sum(n)
        local_n=[e.shots for e in c['plan'].experiments]
        part=dict(n=sum(n),settings=len(n),envelope=envelope,width=width,local_width=c['overhead']/SHOTS)
        for label,profile in [('mean',mean_rates),('edge',rates)]:
            part['exposure_'+label]=exposure(n,c['loads'],profile)
            part['local_'+label]=part['local_width']+exposure(local_n,c['loads'],profile)**2
        parts.append(part)
    assert start == len(counts)
    scores = {f'joint_{kind}_{label}': fsum(p[kind]+p['exposure_'+label]**2 for p in parts)/len(parts)
              for kind in ('width','envelope') for label in ('mean','edge')}
    return parts, scores


def choose(instance,pools,rates):
    mean_rates=dict.fromkeys(rates, fsum(rates.values())/len(rates))
    combos=[]
    for pair in product(*pools):
        weights=[e.weight for c in pair for e in c['plan'].experiments]
        if len(weights)>LIMITS.max_experiments or len(weights)*LIMITS.min_shots_per_experiment>SHOTS:
            continue
        ns=allocate_shots(weights,SHOTS,LIMITS.min_shots_per_experiment)
        parts,scores=score_pair(pair,ns,rates,mean_rates)
        choices=tuple(c['plan'].strategy for c in pair)
        combos.append(dict(choices=choices,parts=parts,scores=scores))
    if not combos: raise InfeasiblePlan('no feasible pair')
    available={tuple(c['choices']):c for c in combos}
    selected={}
    selected['starter']=tuple(min(cs,key=lambda c:(c['plan'].strategy!='direct',c['overhead'],c['depth']))['plan'].strategy for cs in pools)
    for label,profile in [('mean',mean_rates),('edge',rates)]:
        def local_key(c):
            n=[e.shots for e in c['plan'].experiments]
            return (c['overhead']/SHOTS+exposure(n,c['loads'],profile)**2,
                    c['plan'].strategy!='direct',len(n))
        selected['local_'+label]=tuple(min(cs,key=local_key)['plan'].strategy for cs in pools)
    for method in METHODS[3:]:
        def joint_key(c):
            return (c['scores'][method],sum(s!='direct' for s in c['choices']),
                    sum(p['settings'] for p in c['parts']),tuple(STRATEGIES.index(s) for s in c['choices']))
        selected[method]=min(combos,key=joint_key)['choices']
    assert all(key in available for key in selected.values()), 'independent choice exceeded global budget'
    return selected, combos


def assemble(instance,pools,choice):
    prepared={}
    for name,cs,winner in zip(instance.targets,pools,choice,strict=True):
        source=next(c['plan'] for c in cs if c['plan'].strategy==winner)
        prepared[name]=replace(source,experiments=[replace(e) for e in source.experiments],
                               metadata=source.metadata.copy())
    with patch.object(participant,'build_plan',side_effect=lambda target,*args,**kwargs:
                      prepared[target.metadata['target_name']]):
        return plan_bundle(instance,'participant',limits=LIMITS)


def experiment(case,index):
    instance=case.instance
    pools=pool_for(instance)
    profiles=fresh_profiles(instance.base.hardware)
    setups={k:choose(instance,pools,r) for k,r in profiles.items()}
    # Reference oracle only after every choice for both calibration maps is fixed.
    state=Statevector.from_instruction(instance.base.circuit)
    ideals={k:float(state.expectation_value(o).real) for k,o in instance.targets.items()}
    output={}
    for label,rates in profiles.items():
        selected,combos=setups[label]
        records={}
        for choice in dict.fromkeys(selected.values()):
            bundle=assemble(instance,pools,choice)
            score=next(c for c in combos if c['choices']==choice)
            actual=[sum(e.shots for e in p.experiments) for p in bundle.target_plans.values()]
            assert actual==[p['n'] for p in score['parts']] and sum(actual)==SHOTS
            rows=[]
            with patch.object(engine,'_noise_model',noise_model(rates)):
                for rep in range(REPEATS):
                    seed=int(np.random.SeedSequence([MEASUREMENT_SEED,index,rep]).generate_state(1)[0])
                    run=execute_bundle(instance,bundle,seed=seed)
                    assert run['physical_shots']==SHOTS and run['qiskit_reconstruction_agrees']
                    est={k:y['estimate'] for k,y in run['targets'].items()}
                    errors={k:(y-ideals[k])**2 for k,y in est.items()}
                    rows.append(dict(rep=rep,seed=seed,estimate=est,squared_error=errors,
                                     mse=fsum(errors.values())/len(errors),physical_shots=run['physical_shots']))
            records['|'.join(choice)]=rows
        output[label]=dict(selected={k:'|'.join(v) for k,v in selected.items()}, pairs=combos,
                           rates={f'{a},{b}':r for (a,b),r in rates.items()}, records=records)
    return dict(case_id=case.case_id,family=instance.base.family,circuit_seed=instance.base.seed,
                ideal=ideals,target_names=list(instance.targets),profiles=output)


def summarize(cases):
    rmse={}
    changes={}
    per_case={}
    for c in cases:
        for label, block in c['profiles'].items():
            key=c['case_id']+'/'+label
            per_case[key]={}
            for m,winner in block['selected'].items():
                mses=[r['mse'] for r in block['records'][winner]]
                per_case[key][m]=sqrt(fsum(mses)/len(mses))
    for m in METHODS:
        rmse[m]=sqrt(fsum(v[m]**2 for v in per_case.values())/len(per_case))
        changes[m]={base:sum(c['profiles'][l]['selected'][m]!=c['profiles'][l]['selected'][base]
                              for c in cases for l in c['profiles']) for base in METHODS}
    return dict(circuits=len(cases),conditions=len(per_case),shots=SHOTS,replicates=REPEATS,
                rmse=rmse,changed_conditions=changes,case_rmse=per_case,
                hotspot_changes={m:sum(c['profiles']['left']['selected'][m]!=c['profiles']['center']['selected'][m]
                                       for c in cases) for m in METHODS})


def archive_diagnostic():
    root=ROOT/'benchmark/results/validation'
    case=next(c for c in load_suite(root/'suite/manifest.json') if c.case_id=='validation-modular-direct-feasible-0')
    rates={tuple(e):case.instance.base.hardware.two_qubit_error*(1+0.1*sum(e))
           for e in case.instance.base.hardware.edges(case.instance.base.max_width)}
    selected,combos=choose(case.instance,pool_for(case.instance),rates)
    old=json.loads((root/'cases'/f'{case.case_id}.json').read_text())
    known={tuple(p['choices'][t] for t in case.instance.targets):m for m,p in old['plans'].items()}
    historical={}
    for choice in dict.fromkeys(selected.values()):
        if choice in known:
            rows=[r['mse'] for r in old['rows'] if r['mode']==known[choice]]
            historical['|'.join(choice)]=sqrt(fsum(rows)/len(rows))
    return dict(case_id=case.case_id, selected=selected, pairs=combos, historical_rmse=historical,
                fresh_measurements=False)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output',type=Path,default=ROOT/'benchmark/results/followup')
    out=ap.parse_args().output
    out.mkdir(parents=True,exist_ok=True)
    frozen=dict(files={f.name:file_hash(f) for f in [Path(__file__),*sorted((ROOT/'python/wqcc_planner').glob('*.py'))]},
                environment=environment(),specs=list(specs()),width=4,shots=SHOTS,repeats=REPEATS,
                measurement_seed=MEASUREMENT_SEED,methods=list(METHODS),profiles={'left':[0.056,0.003,0.003],
                'center':[0.003,0.056,0.003]},description='Bidirectional rates per undirected coupler in order 01,12,23; same seed across profiles/policies; exact record reuse for identical ordered strategies within a profile. Equal weight per circuit, profile, replicate, target. Fresh circuit generator seeds fixed before measurement. Width proxy denotes maximum QPD overhead over target shots.')
    lock=out/'design.json'
    if lock.exists() and json.loads(lock.read_text())!=frozen:
        raise ValueError('Design changed, choose a fresh output path.')
    write_json(lock,frozen)
    output=[]
    for i,spec in enumerate(frozen['specs']):
        path=out/(spec['case_id']+'.json')
        if not path.exists():
            print('Run',spec['case_id'],flush=True)
            write_json(path,experiment(case_from_spec(spec,shots=SHOTS),i))
        output.append(json.loads(path.read_text()))
    scores=summarize(output)
    write_json(out/'summary.json',scores)
    print(json.dumps(scores['rmse']),flush=True)
    print('Archived modular diagnostic',flush=True)
    write_json(out/'archived-modular.json',archive_diagnostic())


if __name__=='__main__':
    main()
