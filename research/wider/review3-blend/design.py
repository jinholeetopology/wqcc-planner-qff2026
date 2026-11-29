"""Freeze Reviewer 3's serving weights and a separate risk-confirmation sample."""
from pathlib import Path
from hashlib import sha256
from statistics import mean,stdev,NormalDist
from math import ceil
import json
import numpy as np

HERE=Path(__file__).resolve().parent
WIDE=HERE.parent
LOCK=HERE/'frozen.json'
def digest(path):
    return sha256(path.read_bytes()).hexdigest()

def dump(path,data):
    path.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')

def terms(r):
    if not r['feasible']: return 0.,0.
    y=r['ideal'][0]; c=r['cut_means'][0]; d=r['direct_means'][0]
    vc=r['separate_var'][0]; vd=(1-d*d)/r['mag_full']
    return vc-(c-y)*(d-c),vc+vd+(d-c)**2

def freeze():
    archives=[WIDE/'native-results.json',WIDE/'native-confirmation.json',WIDE/'pilot/holdout.json',WIDE/'joint-confirmation/holdout.json']
    rs=[json.loads(p.read_text())['cases'] for p in archives]
    prior={r['seed'] for rows in rs for r in rows}
    normal=NormalDist()
    coefficient=.08
    deltas=[-coefficient*h+coefficient**2*a/2 for h,a in [terms(r) for r in rs[-1] if r['width']==6]]
    effect,sd=mean(deltas),stdev(deltas)
    need=ceil(((normal.inv_cdf(.975)+normal.inv_cdf(.90))*sd/effect)**2)
    n=512
    assert n>=need
    seeds={}
    for width,size,stream in zip((6,8),(n,32),np.random.SeedSequence(36401325).spawn(2),strict=True):
        rng=np.random.default_rng(stream)
        group=[]
        while len(group)<size:
            seed=int(rng.integers(1,2**31))
            if seed not in prior:
                prior.add(seed); group.append(seed)
        seeds[str(width)]=group
    return dict(archived_sha256={str(p.relative_to(WIDE)):digest(p) for p in archives},weights={'6':coefficient,'8':0.},seeds=seeds,
        budget=12000,pilot=0,seed_draw='SeedSequence(36401325).spawn(2), unique uniform integers in [1,2^31), excluding all native archive seeds.',
        outcome='Equal-weight endpoint and magnetization finite-shot MSE. Primary comparison paired fixed 8% minus zero at width 6, two-sided 95% t CI plus 19999 paired seed bootstrap percentile replicates (seed 369629). 8q is identity control. Keep all infeasible direct fallbacks. Do not change graph partitions, allocations or measurements. Reconstruct prior raw joint bitstrings and obtain new first four feasible cases/width for bitmask and budget checks.',
        development_gap=effect,development_sd=sd,approx_n_for_90pct_power=need,approx_planned_power=normal.cdf(abs(effect)*n**.5/sd-normal.inv_cdf(.975)))
if __name__=='__main__':
    d=freeze()
    if LOCK.exists() and json.loads(LOCK.read_text())!=d: raise ValueError('Locked design differs')
    dump(LOCK,d);print(digest(LOCK),d['approx_n_for_90pct_power'],d['approx_planned_power'])
