"""Evaluate the frozen integer reallocation and integrate both looks of the pilot tree."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import json
from math import fsum,prod
import sys
import os

import numpy as np
from scipy.stats import t

from design import B,FIRST,LAST,K,HERE,WIDE,SCALES,digest,dump,stage_arrays
sys.path.insert(0,str(WIDE/'joint-confirmation'))
from evaluate import native,build_inputs,mag_indices,trimmed,Population


def endpoint_ledger(full,indices,nmag,goal,floor):
    nold=np.asarray(full)[indices]
    extra=nmag-goal
    if extra>=0:
        portion,rem=np.divmod(nold*extra,sum(nold))
        portion[np.argsort(-rem,kind='stable')[:extra-int(sum(portion))]]+=1
        active=nold+portion
    else:
        active=trimmed(nold,floor,-extra)
    out=full.copy()  # The endpoint-only covariance reads indices, never the other slots.
    out[indices]=active
    assert active.min()>=floor and sum(active)+goal==B
    return out


def early_score(r,design):
    init,ret,da,ja,la=stage_arrays(r)
    lo,hi=design['early_direct_at_most']+1,design['early_joint_at_least']
    probs=np.array([sum(init[:lo]),sum(init[hi:]),init[lo:hi]@ret[lo:hi],
                    init[lo:hi]@(1-ret[lo:hi])])
    assert abs(sum(probs)-1)<1e-12
    return dict(early=float(sum(da[:lo])+sum(ja[hi:])+sum(la[lo:hi])),
                fixed=float(sum(la)),leaf_probabilities=probs.tolist(),
                expected_pilot=float(FIRST+sum(probs[2:])*(LAST-FIRST)))


def work(job):
    w,seed,d=job
    req,compiled,targets,cx,cross,cut=build_inputs((w,seed,{},B))
    ev=native.Evaluator(req.base.hardware,w)
    obs=native.Statevector.from_instruction(req.base.circuit)
    ideal=np.asarray([obs.expectation_value(req.targets[name]).real for name in native.NAMES])
    direct=native.shared_direct(req,ideal,ev,native.Evaluator(native.IDEAL,w))
    dr=direct['mse']
    rec=dict(width=w,seed=seed,cx=int(cx),feasible=cut is not None,direct=dr,
             joint=dr,reallocated=dr,queried=False)
    if w==6: rec.update(early=dr,fixed=dr,expected_pilot=0.)
    if cut is None: return rec
    streams,polys,full=cut
    mag=mag_indices(polys,w)
    mag_set=set(mag)
    indices=[i for i in range(len(full)) if i not in mag_set]
    nm=int(sum(full[mag]));floor=max(2,max(max(Counter(word).values(),default=0) for _,word in polys[0]))
    means=np.array([ev.expectation(e) if i in indices else 0. for i,e in enumerate(streams)])
    pop=Population([polys[0]],means)
    endpoint=fsum(c*prod(means[i] for i in word) for c,word in polys[0])
    const=(endpoint-ideal[0])**2+(direct['mean'][1]-ideal[1])**2
    v=B*direct['variance'][1]
    def risk(n,m):
        return float((const+pop.covariance(n)[0,0]+v/m)/2)
    joint=risk(full,nm)
    vals=[]
    for scale in SCALES:
        goal=round(scale*nm)
        changes=endpoint_ledger(full,indices,nm,goal,floor)
        vals.append(risk(changes,goal))
    scale=d['scale'][str(w)];goal=round(nm*scale)
    changes=endpoint_ledger(full,indices,nm,goal,floor)
    rec.update(joint=joint,reallocated=vals[SCALES.index(scale)],grid=vals,
               mag_full=nm,new_mag=goal,original_endpoint_ledger=full[indices].tolist(),
               new_endpoint_ledger=changes[indices].tolist(),floor=floor)
    assert abs(joint-vals[SCALES.index(1.)])<1e-14
    if w!=6:return rec
    rec.update(early=joint,fixed=joint)
    if cx>7:return rec
    main=trimmed(full,floor,LAST)
    nm_main=int(sum(main[mag]))
    rec.update(queried=True,joint_main=risk(main,nm_main),
               direct_main=dr+np.mean(direct['variance'])*LAST/(B-LAST),
               direct_variances=direct['variance'],direct_means=direct['mean'],
               early_ledger=dict(endpoint=int(sum(full[indices])),joint=nm-FIRST),
               continuation_ledger=dict(endpoint=int(sum(main[indices])),joint=nm_main))
    assert nm>FIRST and FIRST+sum(rec['early_ledger'].values())==B
    assert LAST+sum(rec['continuation_ledger'].values())==B
    rec.update(early_score(rec,d))
    return rec


def paired(vals,adjust=3):
    vals=np.asarray(vals)
    m=float(np.mean(vals));s=float(np.std(vals,ddof=1)/np.sqrt(len(vals)))
    radius=t.ppf(1-.025/adjust,len(vals)-1)*s
    return dict(gap=m,se=s,interval=[m-radius,m+radius],lower=int(sum(vals<-1e-12)),tie=int(sum(abs(vals)<=1e-12)),higher=int(sum(vals>1e-12)))


def stopping_summary(group,d):
    active=[r for r in group if r['queried']]
    return dict(fixed=float(np.mean([r['fixed'] for r in group])),early=float(np.mean([r['early'] for r in group])),
                queried=len(active),early_vs_fixed=paired([r['early']-r['fixed'] for r in group]),
                early_vs_joint_descriptive=paired([r['early']-r['joint'] for r in group],1),
                expected_pilot_per_query=float(np.mean([r['expected_pilot'] for r in active])),
                expected_leaf_counts=np.sum([r['leaf_probabilities'] for r in active],axis=0).tolist())


def main():
    d=json.loads((HERE/'design.json').read_text())
    for p,h in d['input_hashes'].items(): assert digest(WIDE/p)==h
    jobs=[(int(w),s,d) for w,seeds in d['seeds'].items() for s in seeds]
    with ProcessPoolExecutor(max_workers=int(os.environ.get('WQCC_EXT_WORKERS','4'))) as pool:
        records=[]
        for i,r in enumerate(pool.map(work,jobs),1):
            records.append(r)
            if i%16==0:print(i,flush=True)
    summary={}
    for w in (6,8):
        group=[r for r in records if r['width']==w]
        s=dict(n=len(group),feasible=sum(r['feasible'] for r in group),
               joint=float(np.mean([r['joint'] for r in group])),
               reallocated=float(np.mean([r['reallocated'] for r in group])),
               reallocation_gap=paired([r['reallocated']-r['joint'] for r in group]),
               exact_grid_average=[float(np.mean([r['grid'][j] if r['feasible'] else r['direct'] for r in group])) for j in range(len(SCALES))])
        if w==6:s.update(stopping_summary(group,d))
        summary[str(w)]=s
    dump('results.json',dict(design_sha256=digest(HERE/'design.json'),summary=summary,cases=records))
    print(summary)


if __name__=='__main__':main()
