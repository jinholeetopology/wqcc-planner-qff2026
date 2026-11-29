"""Freeze two no-label-at-serve-time extensions using the earlier 256-seed-per-width panel."""
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy.stats import binom

HERE=Path(__file__).resolve().parent
WIDE=HERE.parent
B=12000
FIRST=64
LAST=256
K=162
SCALES=[.375,.5,.625,.75,.875,1.,1.125,1.25,1.5]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def dump(name,value):
    (HERE/name).write_text(json.dumps(value,indent=2,allow_nan=False)+'\n')


def pmfs(p):
    x=np.arange(FIRST+1)
    init=binom.pmf(x,FIRST,p)
    ret=binom.cdf(K-x,LAST-FIRST,p)
    assert abs(init@ret-binom.cdf(K,LAST,p))<1e-12
    return init,ret


def leaf_costs(r):
    # For a 64-shot early cut, charge all 64 shots to its joint measurement.
    # The fixed 256-shot continuation keeps the archived proportional trim.
    n=r['mag_full']
    v=B*r['direct_variances'][1]
    jm=r['joint']+v*.5*(1/(n-FIRST)-1/n)
    dm=r['direct']+np.mean(r['direct_variances'])*FIRST/(B-FIRST)
    return dm,jm


def stage_arrays(r):
    init,ret=pmfs((1+r['direct_means'][0])/2)
    dm,jm=leaf_costs(r)
    late=ret*r['direct_main']+(1-ret)*r['joint_main']
    return init,ret,init*dm,init*jm,init*late


def fit():
    xfile=WIDE/'pilot/holdout.json'
    gfile=WIDE/'pilot/grouped-holdout.json'
    older=json.loads(xfile.read_text())['cases']
    group=json.loads(gfile.read_text())['cases']
    grid={}; scales={}
    choices=np.zeros((3,FIRST+1))
    for w in [6,8]:
        costs=np.zeros(len(SCALES))
        for r,g in zip(older,group,strict=True):
            assert (r['seed'],r['width'])==(g['seed'],g['width'])
            if r['width']!=w or 'mag_full' not in g:continue
            n=g['mag_full']; a=r['cut_variance'][0]*(B-n); v=B*r['direct_variance'][1]
            for i,s in enumerate(SCALES):
                nnew=round(n*s)
                costs[i]+=(a/(B-nnew)+v/nnew)/2
            if w==6 and r['cx']<=7:
                assert r['route']=='query'
                united=dict(mag_full=n,joint=g['group_graph'],direct=r['direct_full'],
                            direct_variances=r['direct_variance'],direct_means=r['direct_mean'],
                            joint_main=g['group_cut_main'],direct_main=r['direct_main'])
                choices+=np.asarray(stage_arrays(united)[2:])
        scales[str(w)]=SCALES[int(np.argmin(costs))]
        grid[str(w)]=list(costs)
    # d < h. Direct if first count <= d; joint if first count >= h.
    # (-1,65) retains every case to 256. Ties prefer fewer early exits.
    def obj(pair):
        d,h=pair
        return choices[0,:d+1].sum()+choices[2,d+1:h].sum()+choices[1,h:].sum()
    pairs=[(d,h) for d in range(-1,65) for h in range(d+1,66)]
    best=min(pairs,key=lambda s:(obj(s),s[0]+65-s[1],s))
    files=[xfile,gfile,WIDE/'joint-confirmation/holdout.json',WIDE/'native-confirmation.json',WIDE/'native-results.json',WIDE/'review3-blend/frozen.json']
    old=set()
    for p in files:
        data=json.loads(p.read_text())
        if 'cases' in data: old.update(r['seed'] for r in data['cases'])
        else:
            for seeds in data['seeds'].values():old.update(seeds)
    seeds={}
    for w,rgen in zip([6,8],np.random.SeedSequence(202611291819).spawn(2),strict=True):
        rng=np.random.default_rng(rgen); sample=[]
        while len(sample)<64:
            s=int(rng.integers(1,2**31))
            if s not in old:old.add(s);sample.append(s)
        seeds[str(w)]=sample
    return dict(input_hashes={str(p.relative_to(WIDE)):digest(p) for p in files},
        seed_draw='SeedSequence(202611291819) with distinct streams, 64 per width, exclude earlier native and reviewer blend seeds',
        budget=B,grid=SCALES,development_variance_sums=grid,scale=scales,
        early_direct_at_most=best[0],early_joint_at_least=best[1],terminal_direct_at_most=K,
        development_early_minus_fixed_per_draw=float((obj(best)-obj((-1,65)))/256),seeds=seeds,
        endpoints='Three primary extension contrasts: reallocated-minus-inherited joint no-pilot by width, and early-minus-fixed pilot at six qubits. Paired t intervals, family alpha .05/3. Early-minus-no-pilot is descriptive. Equal weight both targets; infeasible -> direct. These extensions are tested separately from the 8% blend.')


if __name__=='__main__':
    d=fit()
    if (HERE/'design.json').exists(): assert json.loads((HERE/'design.json').read_text())==d
    dump('design.json',d)
    print(d['scale'],d['early_direct_at_most'],d['early_joint_at_least'],d['development_early_minus_fixed_per_draw'])
