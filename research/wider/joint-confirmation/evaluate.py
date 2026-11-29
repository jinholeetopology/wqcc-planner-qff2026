"""Independently confirm joint readout and evaluate the frozen six-qubit paid rule."""
from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from math import fsum, prod, sqrt
from pathlib import Path
import json
import sys

import numpy as np
from scipy.stats import binom

from freeze import HERE, WIDE, digest, dump
sys.path.insert(0,str(WIDE/'pilot'))
from paid_rule import build_inputs, counts, positive_count, trimmed, native
from c2_reuse import Population

LOCK=HERE/'design.json'


def load_design():
    d=json.loads(LOCK.read_text())
    for name,h in d['training_sha256'].items():
        assert digest(WIDE.parent/name)==h
    return d


def stream_seed(w,seed,stage,setting=0):
    return int(np.random.SeedSequence([9306417,w,seed,stage,setting]).generate_state(1)[0])


def mag_indices(polys,w):
    terms=[(c,word) for c,word in polys[1] if c]
    assert len(terms)==w and all(len(word)==1 and abs(c-1/w)<1e-13 for c,word in terms)
    indices=[word[0] for _,word in terms]
    primary={i for c,word in polys[0] if c for i in word}
    assert len(set(indices))==w and not primary.intersection(indices)
    return indices


def score(job):
    width,seed,b,m,k,cx_limit=job
    req,compiled,targets,cx,crossing,cut=build_inputs((width,seed,{},b))
    query=cut is not None and width==6 and cx<=cx_limit
    pilot=m if query else 0
    if cut:
        streams,polys,full=cut
        mag=mag_indices(polys,width)
        floor=max(2,max(max(Counter(word).values(),default=0) for terms in polys for _,word in terms))
        main=trimmed(full,floor,pilot)
    ev=native.Evaluator(req.base.hardware,width)
    # Serving selections use only compilation information and measured pilot counts.
    # The means/ideal below score all potential main-stage outcomes independently.
    obs=native.Statevector.from_instruction(req.base.circuit)
    ideal=np.array([obs.expectation_value(req.targets[t]).real for t in native.NAMES])
    d=native.shared_direct(req,ideal,ev,native.Evaluator(native.IDEAL,width))
    direct=d['mse']
    record=dict(width=width,seed=seed,cx=int(cx),crossing=crossing,query=query,pilot_shots=pilot,
                main_shots=b-pilot,ideal=ideal.tolist(),direct=direct,direct_means=d['mean'],
                direct_variances=d['variance'])
    if not cut:
        record.update(feasible=False,separate=direct,joint=direct)
        if width==6: record.update(paid=direct,observed_branch='direct')
        return record
    mu=np.array([ev.expectation(s) for s in streams])
    mean=np.array([fsum(c*prod(mu[i] for i in word) for c,word in terms) for terms in polys])
    cov=Population(polys,mu)
    var=np.diag(cov.covariance(full))
    mainvar=np.diag(cov.covariance(main)) if pilot else var
    mag_full=int(sum(full[mag]))
    mag_main=int(sum(main[mag]))
    direct_mag_one=b*d['variance'][1]
    bsep=mean[1]-ideal[1]
    bjoint=d['mean'][1]-ideal[1]
    p_bias=(mean[0]-ideal[0])**2
    separate=float(np.mean((mean-ideal)**2+var))
    joint=(p_bias+var[0]+bjoint**2+direct_mag_one/mag_full)/2
    joint_main=(p_bias+mainvar[0]+bjoint**2+direct_mag_one/mag_main)/2
    assert abs(var[1]-sum((1-mu[i]**2)/full[i] for i in mag)/width**2)<1e-12
    # Nonnegative covariance and allocation terms, plus the marginal-law mismatch.
    moment=ev.terminal(compiled)
    assert len(targets[1])==width
    sj=sum(sqrt(max(0,1-moment(mask)**2)) for coef,mask in targets[1])
    ss=sum(sqrt(max(0,1-mu[i]**2)) for i in mag)
    v_sep=var[1]
    v_joint=direct_mag_one/mag_full
    scale=width**2*mag_full
    allocation=(scale*v_sep-ss**2)/scale
    dependence=(sj**2-width**2*direct_mag_one)/scale
    marginals=(ss**2-sj**2)/scale
    assert min(allocation,dependence)>-1e-12
    assert abs(v_sep-v_joint-allocation-dependence-marginals)<1e-12
    assert abs(2*(joint-separate)-(bjoint*bjoint-bsep*bsep+v_joint-v_sep))<1e-12
    record.update(feasible=True,full_ledger=full.tolist(),main_ledger=main.tolist(),
                  mag_indices=mag,mag_full=mag_full,mag_main=mag_main,
                  cut_means=mean.tolist(),separate_var=var.tolist(),main_endpoint_var=mainvar[0],
                  joint_mag_var=v_joint,mag_bias_price=bjoint*bjoint-bsep*bsep,
                  mag_var_saving=v_sep-v_joint,separate=separate,joint=joint,
                  allocation_saving=allocation,covariance_saving=dependence,marginal_shift=marginals)
    if width==6:
        q=0.
        branch='joint'
        if query:
            p=(1+d['mean'][0])/2
            q=float(binom.cdf(k,m,p))
            raw=counts(ev.simulator,compiled,m,stream_seed(width,seed,1))
            positive=positive_count(raw,targets[0][0][1])
            branch='direct' if positive<=k else 'joint'
            record.update(pilot_positive=positive)
        dm=direct+float(np.mean(d['variance']))*pilot/(b-pilot)
        paid=q*dm+(1-q)*joint_main
        assert joint_main>=joint-1e-12
        record.update(paid=paid,joint_main=joint_main,direct_main=dm,q_direct=q,observed_branch=branch)
    return record


def jobs(d):
    return [(int(w),seed,d['budget'],d['pilot_shots'],d['cutoff'],d['gate_cx_max'])
            for w,seeds in d['seeds'].items() for seed in seeds]


def main():
    parser=ArgumentParser()
    parser.add_argument('--workers',type=int,default=6)
    args=parser.parse_args()
    d=load_design()
    cases=jobs(d)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        results=[]
        for i,row in enumerate(pool.map(score,cases),1):
            results.append(row)
            if i%64==0: print(i,'/',len(cases),flush=True)
    dump(HERE/'holdout.json',dict(design_sha256=digest(LOCK),cases=results))


if __name__=='__main__':
    main()
