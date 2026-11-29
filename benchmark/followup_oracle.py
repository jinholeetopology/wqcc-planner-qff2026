"""Score every feasible fresh-case bundle by post-hoc population risk; no oracle access at selection."""
import argparse
from collections import Counter
from itertools import product
import json
from math import fsum, sqrt
from pathlib import Path

from followup import (ROOT, METHODS, SHOTS, LIMITS, allocate_shots, case_from_spec, file_hash,
                      fresh_profiles, pool_for, write_json)
from modular_moments import IDEAL, circuit_key, parity_mean, self_check, target_risk


def exact_case(case, observed):
    instance=case.instance
    pools=pool_for(instance)
    targets=list(instance.targets)
    caches={}
    results={}
    for label,edge_rates in fresh_profiles(instance.base.hardware).items():
        table=observed['profiles'][label]
        means={}
        for name,candidates in zip(targets,pools,strict=True):
            for candidate in candidates:
                plan=candidate['plan']
                vector=[]
                ideal=[]
                for exp in plan.experiments:
                    key=circuit_key(exp.circuit,exp.parity_mask)
                    for tag,profile,rates in [(label,instance.base.hardware,edge_rates),('ideal',IDEAL,None)]:
                        if (key,tag) not in caches:
                            caches[key,tag]=parity_mean(exp.circuit,exp.parity_mask,profile,edge_rates=rates)
                    vector.append(caches[key,label])
                    ideal.append(caches[key,'ideal'])
                ref=observed['ideal'][name]
                assert abs(target_risk(plan,ideal,ref,[2]*len(ideal))['bias'])<1e-9
                means[name,plan.strategy]=vector
        pairs={}
        for pair in product(*pools):
            choices=[c['plan'].strategy for c in pair]
            weights=[e.weight for c in pair for e in c['plan'].experiments]
            if len(weights)>LIMITS.max_experiments or len(weights)*LIMITS.min_shots_per_experiment>SHOTS:
                continue
            ledger=allocate_shots(weights,SHOTS,LIMITS.min_shots_per_experiment)
            spec=next(c for c in table['pairs'] if c['choices']==choices)
            i=0
            details={}
            for name,c,part in zip(targets,pair,spec['parts'],strict=True):
                plan=c['plan']
                n=len(plan.experiments)
                ns=ledger[i:i+n]
                i+=n
                assert len(ns)==part['settings'] and sum(ns)==part['n']
                details[name]=target_risk(plan,means[name,plan.strategy],observed['ideal'][name],ns)
                assert details[name]['variance']<=part['envelope']+1e-10
            assert i==len(ledger)
            loss=fsum(t['mse'] for t in details.values())/len(targets)
            pairs['|'.join(choices)]=dict(targets=details,mse=loss)
        assert len(pairs)==len(table['pairs'])
        best=min(v['mse'] for v in pairs.values())
        winners=[k for k,v in pairs.items() if abs(v['mse']-best)<=1e-12]
        results[label]=dict(pairs=pairs, oracle_mse=best,oracle_choices=winners,
                            method_mse={m:pairs[k]['mse'] for m,k in table['selected'].items()},
                            method_regret={m:pairs[k]['mse']-best for m,k in table['selected'].items()})
    return results


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input',type=Path,default=ROOT/'benchmark/results/followup')
    ap.add_argument('--output',type=Path)
    args=ap.parse_args()
    output=args.output or args.input/'population.json'
    design=json.loads((args.input/'design.json').read_text())
    self_check()
    cases={}
    for spec in design['specs']:
        print('Population risk',spec['case_id'],flush=True)
        record=json.loads((args.input/(spec['case_id']+'.json')).read_text())
        cases[spec['case_id']]=exact_case(case_from_spec(spec,shots=SHOTS),record)
    blocks=[b for c in cases.values() for b in c.values()]
    rmse={m:sqrt(fsum(b['method_mse'][m] for b in blocks)/len(blocks)) for m in METHODS}
    oracle_mse=fsum(b['oracle_mse'] for b in blocks)/len(blocks)
    regret={m:fsum(b['method_regret'][m] for b in blocks)/len(blocks) for m in METHODS}
    wins={m:sum(b['method_regret'][m]<=1e-12 for b in blocks) for m in METHODS}
    head_to_head={}
    for m in METHODS:
        for base in METHODS:
            if m==base: continue
            diffs=[b['method_mse'][m]-b['method_mse'][base] for b in blocks]
            head_to_head[m+'/'+base]=dict(better=sum(d < -1e-12 for d in diffs),
                                          tied=sum(abs(d)<=1e-12 for d in diffs),
                                          worse=sum(d>1e-12 for d in diffs))
    truth=dict(method='Offline signed-density parity propagation for every feasible pair; same native synthetic channels and exact integer ledger. All zero-noise means independently verified against the original ideal target. Reported risks include squared hardware bias and the independent-product sampling variance.',
               sha256={p.name:file_hash(p) for p in [Path(__file__),Path(__file__).with_name('modular_moments.py'),args.input/'design.json']},
               cases=cases,population_rmse=rmse,oracle_rmse=sqrt(oracle_mse),mean_mse_regret=regret,
               condition_oracle_ties=wins,pairwise=head_to_head,number_of_conditions=len(blocks))
    write_json(output,truth)
    print({k:truth[k] for k in ('population_rmse','oracle_rmse','condition_oracle_ties')},flush=True)


if __name__=='__main__':
    main()
