"""Isolate record reuse at fixed allocation using the original joint-confirmation circuits."""
from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
from functools import lru_cache
from hashlib import sha256
from itertools import permutations
import json
from math import fsum, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.stats import t

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / 'joint-confirmation'
sys.path.insert(0, str(HERE.parent/'pilot'))
from paid_rule import get_template, native

BUDGET = 12000


def save(name, x):
    (HERE/name).write_text(json.dumps(x, indent=2, allow_nan=False)+'\n')


@lru_cache(maxsize=None)
def template():
    return get_template()


def partition_moments(counts, covariance):
    """Var(T) and Var(J) for separate records versus shared joint records."""
    diag = np.diag(covariance)
    w = len(counts)
    return float(np.sum(diag/counts)/w**2), float(covariance.sum()/(w**2*sum(counts)))


def row_case(r):
    w, seed = r['width'], r['seed']
    base = dict(width=w, seed=seed, feasible=r['feasible'], direct=r['direct'],
                joint=r['joint'], separate=r['separate'])
    if not r['feasible']:
        return dict(**base, thinned=r['direct'], endpoint_gain=0., mag_price=0.)
    s = deepcopy(template())
    s['kwargs'].update(seed=seed,n_qubits=w,max_width=w,module_size=w//2)
    req = native.case_from_spec(s,shots=BUDGET).instance
    qc = req.base.circuit.copy()
    qc.measure_all()
    qc, = native.engine._compile([qc],req.base)
    ev = native.Evaluator(req.base.hardware, w)
    pair = lru_cache(None)(ev.terminal(qc))
    # engine.plan emits products in simplified observable term order; design_cut
    # preserves that order under stream deduplication. Values in mag_indices are
    # the original per-term class IDs, not physical site indices.
    terms = native.z_terms(req.targets['magnetization_z'].simplify())
    masks = [mask for c,mask in terms]
    assert set(masks)=={1<<q for q in range(w)} and all(abs(c-1/w)<1e-12 for c,_ in terms)
    n = np.array([r['full_ledger'][i] for i in r['mag_indices']])
    mu = np.array([pair(k) for k in masks])
    cov = np.array([[pair(i^j) for j in masks] for i in masks])-np.outer(mu,mu)
    v_thin,v_joint = partition_moments(n,cov)
    assert min(np.linalg.eigvalsh(cov)) > -1e-10
    assert sum(n)==r['mag_full'] and abs(mu.mean()-r['direct_means'][1])<1e-10
    assert abs(v_joint-r['joint_mag_var'])<1e-11
    # Check endpoint mask and original marginal means/variances under this same compiler.
    _, endpoint_mask = native.z_terms(req.targets['primary'])[0]
    assert abs(pair(endpoint_mask)-r['direct_means'][0])<1e-10
    gain=(r['direct_means'][0]-r['ideal'][0])**2+r['direct_variances'][0]-(r['cut_means'][0]-r['ideal'][0])**2-r['separate_var'][0]
    price=v_joint-r['direct_variances'][1]
    assert price>=0 and abs((price-gain)/2-(r['joint']-r['direct']))<1e-11
    thinned = r['joint']+(v_thin-v_joint)/2
    assert v_thin+1e-13>=v_joint
    return dict(**base, masks=masks,secondary_shots=n.tolist(),marginal_means=mu.tolist(),
                thinned=thinned, joint_var=v_joint, thinned_var=v_thin,
                separate_var=r['separate_var'][1], mag_bias_price=r['mag_bias_price'],
                endpoint_gain=gain, mag_price=price)


def contrast(a):
    a=np.asarray(a)
    m=float(a.mean())
    h=float(t.ppf(.975,len(a)-1)*a.std(ddof=1)/sqrt(len(a)))
    return dict(gap=m, descriptive_t95=[m-h,m+h],
                lower=int(sum(a < -1e-12)), equal=int(sum(abs(a)<=1e-12)),
                higher=int(sum(a > 1e-12)))


def summary(rows):
    means={k:fsum(r[k] for r in rows)/len(rows) for k in ('direct','joint','separate','thinned')}
    comparisons={}
    for a,b in [('joint','direct'),('joint','separate'),('joint','thinned'),('thinned','separate')]:
        c=contrast([r[a]-r[b] for r in rows])
        c['relative_percent']=100*c['gap']/means[b]
        comparisons[a+'-minus-'+b]=c
    wts={}
    for alpha in (0,.1,.25,.5,.75,1):
        wts[str(alpha)]=contrast([(1-alpha)*r['mag_price']-alpha*r['endpoint_gain'] for r in rows])
    eg=fsum(r['endpoint_gain'] for r in rows)/len(rows)
    mp=fsum(r['mag_price'] for r in rows)/len(rows)
    crossed=[r['mag_price']/(r['mag_price']+r['endpoint_gain']) for r in rows if r['feasible'] and r['endpoint_gain']>0]
    return dict(n=len(rows), feasible=sum(r['feasible'] for r in rows), means=means,
                contrasts=comparisons, endpoint_gain=eg,mag_price=mp,
                pooled_break_even=mp/(mp+eg), feasibles_with_positive_endpoint_gain=len(crossed),
                conditional_break_even_quantiles=np.quantile(crossed,[.1,.5,.9]).tolist(),
                weights=wts)


def raw_controls(test, rows):
    """Independent assignment permutation conditional on the already saved joint histogram."""
    output=[]
    for item in test:
        r=rows[item['seed']]
        if not r['feasible']: continue
        w=r['width']
        hist=item['arms']['joint']['magnetization_all_z']
        bits=np.array(sorted(int(z) for z in hist))
        counts=np.array([hist[str(z)] for z in bits])
        N=int(counts.sum())
        n=np.array(r['secondary_shots'])
        assert N==sum(n)
        signs=np.array([[(-1)**((int(z)&m).bit_count()%2) for m in r['masks']] for z in bits])
        mu=counts@signs/N
        center=signs-mu
        sample_cov=(center*counts[:,None]).T@center/(N-1)
        vT,vJ=partition_moments(n,sample_cov)
        cond_var=vT-vJ
        joint=float(mu.mean())
        assert abs(joint-item['arms']['joint']['estimates'][1])<1e-12 and cond_var>=0
        # A randomized assignment to logical wires picked independently of the measured signs.
        # Exchangeability makes a seeded shuffle of the histogram exact for an iid stream.
        seed=[2026113027,w,r['seed']]
        samples=np.repeat(bits,counts)
        rng=np.random.default_rng(seed)
        rng.shuffle(samples)
        groups=np.split(samples,np.cumsum(n)[:-1])
        positive=[sum((int(z)&m)==0 for z in group) for group,m in zip(groups,r['masks'],strict=True)]
        thinned=float(np.mean(2*np.array(positive)/n-1))
        output.append(dict(seed=r['seed'],width=w,secondary_shots=N,group_sizes=n.tolist(),
                           assignment_seed=seed,thinned_positive_counts=positive,joint_estimate=joint,
                           thinned_estimate=thinned,separate_estimate=item['arms']['separate']['estimates'][1],
                           conditional_thinning_variance=cond_var))
    return output


def enumerate_check():
    # Exhaust every permutation of a fixed four-record multiset for a 1:3 split.
    records=np.array([[1,1],[1,-1],[-1,-1],[-1,1]])
    n=np.array([1,3])
    vals=[(records[idx[0],0]+np.mean(records[list(idx[1:]),1]))/2 for idx in permutations(range(4))]
    jt=records.mean()
    tvar,jvar=partition_moments(n,np.cov(records.T,ddof=1))
    assert abs(np.mean(vals)-jt)<1e-13 and abs(np.var(vals)-(tvar-jvar))<1e-13


def main():
    enumerate_check()
    path=BASE/'holdout.json'
    archive=json.loads(path.read_text())['cases']
    with ProcessPoolExecutor(max_workers=3) as pool:
        rows=list(pool.map(row_case,archive,chunksize=4))
    by_width={str(w):summary([r for r in rows if r['width']==w]) for w in (6,8)}
    replay_path=BASE/'replay.json'
    controls=raw_controls(json.loads(replay_path.read_text())['cases'],{r['seed']:r for r in rows})
    save('results.json',dict(holdout_sha256=sha256(path.read_bytes()).hexdigest(),cases=rows))
    save('summary.json',by_width)
    save('record-check.json',dict(replay_sha256=sha256(replay_path.read_bytes()).hexdigest(),
                                   additional_service_shots=0,raw_cases=controls))
    print(json.dumps(by_width,indent=2),flush=True)


if __name__=='__main__':
    main()
