"""Exploratory factorial composition on the previously scored 64+64 reallocation panel."""
from concurrent.futures import ProcessPoolExecutor
from math import fsum,prod
import sys,json
import numpy as np
from scipy.stats import t
from design import HERE,WIDE,dump,digest
sys.path.insert(0,str(WIDE/'review3-control'))
from refinements import SCALE,WEIGHT,refined_ledger
sys.path.insert(0,str(WIDE/'joint-confirmation'))
from evaluate import native,build_inputs,mag_indices,Population

def combined(r):
    w,s=r['width'],r['seed']
    joint,allocation=r['joint'],r['reallocated']
    out=dict(width=w,seed=s,joint=joint,reallocated=allocation,feasible=r['feasible'])
    if not r['feasible'] or WEIGHT[w]==0:
        return dict(**out,blend=joint,combined=allocation)
    req,compiled,targets,_,_,cut=build_inputs((w,s,{},12000))
    streams,polys,full=cut; mag=mag_indices(polys,w)
    ids=[i for i in range(len(full)) if i not in mag]
    new,nmag=refined_ledger(full,ids,mag,polys[0],w)
    assert new[ids].tolist()==r['new_endpoint_ledger'] and nmag==r['new_mag']
    ev=native.Evaluator(req.base.hardware,w)
    mu=np.array([ev.expectation(e) if i in ids else 0 for i,e in enumerate(streams)])
    pop=Population([polys[0]],mu)
    c=fsum(k*prod(mu[i] for i in word) for k,word in polys[0])
    state=native.Statevector.from_instruction(req.base.circuit)
    ideal=np.array([state.expectation_value(req.targets[name]).real for name in native.NAMES])
    d=native.shared_direct(req,ideal,ev,native.Evaluator(native.IDEAL,w))
    z=ideal[0]; direct=d['mean'][0];vm=d['variance'][1]*12000
    lam=WEIGHT[w]
    def risk(ledger,nmag,expected):
        vc=float(pop.covariance(ledger)[0,0])
        magrisk=(d['mean'][1]-ideal[1])**2+vm/nmag
        assert abs(((c-z)**2+vc+magrisk)/2-expected)<1e-12
        risk=((c+lam*(direct-c)-z)**2+(1-lam)**2*vc+lam**2*(1-direct**2)/nmag+magrisk)/2
        return risk,vc
    b,vc0=risk(full,r['mag_full'],joint)
    cc,vc1=risk(new,nmag,allocation)
    return dict(**out,blend=b,combined=cc,primary_variance_original=vc0,primary_variance_reallocated=vc1,
                original_mag=r['mag_full'],new_mag=nmag)

def summarize(rows):
    def paired(key):
        gap=np.array([r['combined']-r[key] for r in rows]);avg=float(gap.mean())
        se=gap.std(ddof=1)/len(gap)**.5
        rad=t.ppf(.975,len(gap)-1)*se
        return dict(gap=avg,interval=[avg-rad,avg+rad],lower=int(sum(gap< -1e-12)),ties=int(sum(abs(gap)<=1e-12)),higher=int(sum(gap>1e-12)))
    return dict(n=len(rows),means={a:float(np.mean([r[a] for r in rows])) for a in ['joint','blend','reallocated','combined']},
                comparisons={a:paired(a) for a in ('joint','blend','reallocated')},
                nonadditivity=float(np.mean([r['combined']-r['blend']-r['reallocated']+r['joint'] for r in rows])))

if __name__=='__main__':
    base=WIDE/'review3-extensions'
    source=json.loads((base/'results.json').read_text()); design=json.loads((base/'design.json').read_text())
    assert {str(w):v for w,v in SCALE.items()}==design['scale']
    assert source['design_sha256']==digest(base/'design.json')
    with ProcessPoolExecutor(max_workers=8) as pool: rows=list(pool.map(combined,source['cases']))
    summary={str(w):summarize([r for r in rows if r['width']==w]) for w in (6,8)}
    dump(HERE/'combined.json',dict(input_sha256=digest(base/'results.json'),cases=rows,summary=summary))
    print(json.dumps(summary,indent=2))
