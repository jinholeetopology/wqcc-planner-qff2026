"""A two-stage planner with exact conditional risks and genuinely sampled Aer pilot records."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
from hashlib import sha256
from math import fsum, prod
from pathlib import Path
from types import SimpleNamespace
import json
import sys

import numpy as np
from scipy.stats import binom

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import native
from c2_reuse import Population, estimate
from selector import bounds

DESIGN = HERE/'design.json'


def trimmed(full, floor, spent):
    slack = np.asarray(full, dtype=int)-floor
    capacity = int(sum(slack))
    if not 0 <= spent <= capacity:
        raise ValueError('Pilot costs exceed removable main shots')
    if spent == 0:
        return np.array(full,copy=True)
    whole, residue = np.divmod(spent*slack, capacity)
    count = spent-int(sum(whole))
    whole[np.argsort(-residue,kind='stable')[:count]] += 1
    new = full-whole
    assert np.all(new>=floor) and np.all(new<=full) and sum(full)-sum(new)==spent
    return new


def route(certified, feasible, cx, cfg):
    if not feasible:
        return 'direct'
    if certified in ('cut','direct'):
        return certified
    return 'query' if cx<=cfg['cx_max'] else 'cut'


def after_pilot(positive,cfg):
    return 'direct' if positive<=cfg['direct_if_positive_at_most'] else 'cut'


def random_seed(width, seed, stage, stream=0):
    return int(np.random.SeedSequence([369812,width,seed,stage,stream]).generate_state(1)[0])


def counts(sim, circuit, n, seed):
    result = sim.run(circuit, shots=int(n), seed_simulator=seed).result()
    if not result.success:
        raise RuntimeError(result.status)
    raw = result.get_counts().int_outcomes()
    assert sum(raw.values())==n
    return raw


def positive_count(raw, mask):
    return sum(n for z,n in raw.items() if (int(z)&mask).bit_count()%2==0)


def get_template():
    design=json.loads(native.DESIGN.read_text())
    suite=json.loads((native.RESULTS/'validation/suite/manifest.json').read_text())
    return next(s for s in suite['provenance']['specifications'] if s['case_id']==design['template'])


def build_inputs(job):
    w,seed,cfg,budget=job
    spec=deepcopy(get_template())
    spec['kwargs'].update(seed=seed,n_qubits=w,max_width=w,module_size=w//2)
    req=native.case_from_spec(spec,shots=budget).instance
    _,matched,edges=native.layout_summaries(req)
    crossing=sum(edges.values())-sum(edges[p] for p in matched)
    measured=req.base.circuit.copy()
    measured.measure_all()
    compiled,=native.engine._compile([measured],req.base)
    cx=compiled.count_ops().get('cx',0)
    targets=[native.z_terms(req.targets[n]) for n in native.NAMES]
    assert len(targets[0])==1 and targets[0][0][0]==1. and targets[0][0][1].bit_count()==2
    try:
        streams,polys,full,info=native.design_cut(req,matched)
    except native.engine.InfeasiblePlan:
        assert 6**crossing>256
        return req,compiled,targets,cx,crossing,None
    assert info['recipes']==6**crossing
    return req,compiled,targets,cx,crossing,(streams,polys,full)


def certificate(compiled,targets,cut,hw,width):
    streams,polys,full=cut
    case=SimpleNamespace(direct=compiled,target_terms=targets,polynomials=polys,ledger=full,
                         streams=[(s.circuit,s.parity_mask) for s in streams])
    rates={tuple(q):hw.two_qubit_error*(1+.1*sum(q)) for q in hw.edges(width)}
    lo,hi=bounds(case,hw,rates,32)
    label='cut' if hi < -1e-10 else ('direct' if lo > 1e-10 else 'unresolved')
    return label,[lo,hi]


def population_case(job):
    w,seed,cfg,b=job
    req,compiled,targets,cx,crossing,cut=build_inputs(job)
    hw=req.base.hardware
    cert,interval=certificate(compiled,targets,cut,hw,w) if cut else ('infeasible',None)
    action=route(cert,cut is not None,cx,cfg)
    m=cfg['pilot'] if action=='query' else 0
    if cut:
        streams,polys,full=cut
        floor=max(2,max(max(Counter(word).values(),default=0) for target in polys for _,word in target))
        remaining=trimmed(full,floor,m)
    # Plan and both possible main-stage ledgers have now been frozen.
    ideal_state=native.Statevector.from_instruction(req.base.circuit)
    ideal=np.array([ideal_state.expectation_value(req.targets[t]).real for t in native.NAMES])
    noisy=native.Evaluator(hw,w)
    direct=native.shared_direct(req,ideal,noisy,native.Evaluator(native.IDEAL,w))
    dr=direct['mse']
    dm=dr+float(np.mean(direct['variance']))*m/(b-m)
    rec=dict(width=w,seed=seed,cx=cx,crossing=crossing,cap32=cert,cert_interval=interval,
             route=action,pilot_shots=m,main_shots=b-m,ideal=ideal.tolist(),
             direct_mean=direct['mean'],direct_variance=direct['variance'],direct_full=dr,direct_main=dm)
    if cut:
        mu=np.array([noisy.expectation(e) for e in streams])
        pop=Population(polys,mu)
        mean=np.array([fsum(c*prod(mu[i] for i in word) for c,word in target) for target in polys])
        var=np.diag(pop.covariance(full))
        cr=float(np.mean((mean-ideal)**2+var))
        cm=float(np.mean((mean-ideal)**2+np.diag(pop.covariance(remaining)))) if m else cr
        assert cm>=cr-1e-14
        assert interval[0]-1e-10<=cr-dr<=interval[1]+1e-10
        rec.update(cut_mean=mean.tolist(),cut_variance=var.tolist(),cut_full=cr,cut_main=cm,
                   full_ledger=full.tolist(),main_ledger=remaining.tolist())
    else:
        cr=cm=dr
    q=1. if action=='direct' else 0.
    if m:
        k=cfg['direct_if_positive_at_most']
        prob=(1+direct['mean'][0])/2
        q=float(binom.cdf(k,m,prob))
        assert abs(q-sum(binom.pmf(np.arange(k+1),m,prob)))<1e-12
        mask=targets[0][0][1]
        raw=counts(noisy.simulator,compiled,m,random_seed(w,seed,1))
        positive=positive_count(raw,mask)
        rec.update(pilot_positive=positive,positive_count_cutoff=k,sampled_action=after_pilot(positive,cfg))
    else:
        rec['sampled_action']=action
    paid=q*dm+(1-q)*cm
    expenditure=q*(dm-dr)+(1-q)*(cm-cr)
    assert abs(paid-cr-(q*(dr-cr)+expenditure))<2e-14
    rec.update(prob_direct=q, selection_cost=expenditure, graph=cr, paid=paid,
               certificate_only=cr if cert=='cut' else dr,
               cert_graph=dr if action=='direct' else cr,
               static_gate=dr if action in ('direct','query') else cr,
               width_guard=paid if cfg['participate_if_development_profitable'] else cr,
               oracle_full=min(dr,cr), oracle_main=min(dm,cm) if m else paid)
    return rec


def replay(job):
    fulljob,row=job
    w,seed,cfg,b=fulljob
    req,compiled,targets,_,_,cut=build_inputs(fulljob)
    hw=req.base.hardware
    sim=native.Evaluator(hw,w).simulator
    details={}
    for name,action,budget,stage in [('graph','cut' if cut else 'direct',b,2),
                                     ('paid',row['sampled_action'],row['main_shots'],3)]:
        if action=='direct':
            raw=counts(sim,compiled,budget,random_seed(w,seed,stage))
            est=[fsum(c*(2*positive_count(raw,mask)/budget-1) for c,mask in t) for t in targets]
            data=dict(counts=raw)
        else:
            streams,polys,_=cut
            ledger=row['main_ledger' if name=='paid' else 'full_ledger']
            grouped=defaultdict(list)
            for i,n in enumerate(ledger):
                grouped[n].append(i)
            positive=[0]*len(ledger)
            for j,(n,indices) in enumerate(grouped.items()):
                rs=sim.run([streams[i].circuit for i in indices],shots=n,
                           seed_simulator=random_seed(w,seed,stage,j)).result()
                assert rs.success
                for l,i in enumerate(indices):
                    raw=rs.get_counts(l).int_outcomes()
                    assert sum(raw.values())==n
                    positive[i]=positive_count(raw,streams[i].parity_mask)
            est=estimate(polys,positive,ledger).tolist()
            data=dict(ledger=ledger,positive=positive)
        shots=row['pilot_shots'] if name=='paid' else 0
        assert shots+budget==b
        details[name]=dict(action=action,pilot=shots,main=budget,estimate=est,
                           loss=float(np.mean((np.array(est)-row['ideal'])**2)),**data)
    return dict(width=w,seed=seed,pilot_positive=row.get('pilot_positive'),**details)


def main():
    p=ArgumentParser()
    p.add_argument('--workers',type=int,default=5)
    p.add_argument('--replay',action='store_true')
    args=p.parse_args()
    design=json.loads(DESIGN.read_text())
    digest=sha256(DESIGN.read_bytes()).hexdigest()
    for path,expected in design['inputs_sha256'].items():
        assert sha256((HERE.parent/path).read_bytes()).hexdigest()==expected
    jobs=[(int(w),s,cfg,design['budget']) for w,cfg in design['widths'].items() for s in cfg['seeds']]
    if args.replay:
        source=json.loads((HERE/'holdout.json').read_text())
        assert source['design_sha256']==digest
        records=source['cases']
        ids=set()
        for w in (6,8):
            group=[r for r in records if r['width']==w]
            ids.update(r['seed'] for r in group[:8]+[r for r in group if r['route']=='query'][:4])
        jobs=[(job,row) for job,row in zip(jobs,records,strict=True) if row['seed'] in ids]
        fn,file=replay,'aer-replay.json'
    else:
        fn,file=population_case,'holdout.json'
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        results=[]
        for i,result in enumerate(pool.map(fn,jobs),1):
            results.append(result)
            if i%32==0: print(i,'/',len(jobs),flush=True)
    (HERE/file).write_text(json.dumps(dict(design_sha256=digest,cases=results),indent=2,allow_nan=False)+'\n')
    print(file,len(results),flush=True)


if __name__=='__main__':
    main()
