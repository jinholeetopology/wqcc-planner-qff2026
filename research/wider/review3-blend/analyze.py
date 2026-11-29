"""Paired finite-budget seed risk, robust interval and postprocessing audit."""
from math import sqrt
from pathlib import Path
from statistics import mean,stdev
import json
import numpy as np
from scipy.stats import t
from design import HERE,WIDE,LOCK,digest,dump,terms

def summarize(rows,weight,bootstrap=False):
    xs=np.array([r['gap'] for r in rows])
    n=len(xs); av=float(xs.mean()); se=float(xs.std(ddof=1)/sqrt(n))
    half=t.ppf(.975,n-1)*se
    result=dict(n=n,feasible=sum(r['feasible'] for r in rows),joint=mean(r['joint'] for r in rows),
                blend=mean(r['blend'] for r in rows),paired_difference=av,se=se,ci95=[av-half,av+half],
                percent=100*av/mean(r['joint'] for r in rows),wins=int(sum(xs< -1e-12)),
                ties=int(sum(abs(xs)<=1e-12)),losses=int(sum(xs>1e-12)),
                mean_h=mean(r['h'] for r in rows),mean_a=mean(r['a'] for r in rows),
                shared_direct=mean(r['direct'] for r in rows),
                unblended_beats_direct=sum(r['joint']<r['direct']-1e-12 for r in rows),
                blended_beats_direct=sum(r['blend']<r['direct']-1e-12 for r in rows))
    if bootstrap:
        rng=np.random.default_rng(369629);means=[]
        for start in range(0,19999,400):
            ids=rng.integers(0,n,size=(min(400,19999-start),n))
            means.extend(xs[ids].mean(axis=1))
        result['bootstrap95']=np.quantile(means,[.025,.975]).tolist()
    if weight:
        slope=sum(abs(r['direct_mean']-r['cut_mean']) for r in rows if r['feasible'])*weight/n
        result['fixed_marginal_covariance_tolerance']=-av/(weight*(1-weight))
        bound=sum(sqrt(r['cut_var']*(1-r['direct_mean']**2)/r['mag_shots']) for r in rows if r['feasible'])/n
        result['fixed_marginal_corr_tolerance']=-av/(weight*(1-weight)*bound)
        result['ideal_radius_tolerance']=-av/slope
        result['mean_bias_change']=mean([((r['cut_mean']-r['ideal_endpoint']+weight*(r['direct_mean']-r['cut_mean']))**2-
                                         (r['cut_mean']-r['ideal_endpoint'])**2)/2 if r['feasible'] else 0 for r in rows])
        result['mean_variance_change']=av-result['mean_bias_change']
        result['empirical_weight_positive_root']=2*result['mean_h']/result['mean_a'] if result['mean_a'] else None
    return result

def main():
    d=json.loads(LOCK.read_text()); h=json.loads((HERE/'holdout.json').read_text())
    assert h['design_sha256']==digest(LOCK)
    replay=json.loads((HERE/'records.json').read_text())
    assert replay['design_sha256']==digest(LOCK)
    source=json.loads((WIDE/'joint-confirmation/holdout.json').read_text())['cases']
    prior=set()
    for fn,hashval in d['archived_sha256'].items():
        assert digest(WIDE/fn)==hashval
        prior.update(r['seed'] for r in json.loads((WIDE/fn).read_text())['cases'])
    assert not {r['seed'] for r in h['cases']}.intersection(prior)
    development=json.loads((WIDE/'pilot/holdout.json').read_text())['cases']
    regrouped=json.loads((WIDE/'pilot/grouped-holdout.json').read_text())['cases']
    assert all((r['width'],r['seed'])==(g['width'],g['seed']) for r,g in zip(development,regrouped,strict=True))
    results={}
    for ws,seeds in d['seeds'].items():
        w=int(ws)
        rows=[r for r in h['cases'] if r['width']==w];weight=d['weights'][ws]
        assert [r['seed'] for r in rows]==seeds
        assert [r['seed'] for r in replay['new'] if r['width']==w]==[r['seed'] for r in rows if r['feasible']][:4]
        archive=[r for r in source if r['width']==w];vals=[terms(r) for r in archive]
        old_gap=mean(-weight*hi+weight**2*ai/2 for hi,ai in vals)
        info=summarize(rows,weight,w==6);info['archive_gap']=old_gap
        direct_residual=max(abs(r['blend']-r['joint']-r['gap']) for r in rows)
        assert direct_residual<1e-12
        info['max_expanded_risk_residual']=direct_residual
        assert np.isclose(info['blend']-info['joint'],info['paired_difference'],rtol=0,atol=5e-15)
        train=[(r,g) for r,g in zip(development,regrouped,strict=True) if r['width']==w and 'mag_full' in g]
        hsum=asum=0.
        for r,g in train:
            c=r['cut_mean'][0];q=r['direct_mean'][0];vc=r['cut_variance'][0]
            hsum+=vc-(c-r['ideal'][0])*(q-c)
            asum+=vc+(1-q*q)/g['mag_full']+(c-q)**2
        info['original_unconstrained_weight']=hsum/asum
        assert round(max(0.,min(1.,hsum/asum)),2)==weight
        results[ws]=info
    dump(HERE/'summary.json',dict(design_sha256=digest(LOCK),results=results,raw_cases=len(replay['new']),
                                raw_shots=sum(r['shots'] for r in replay['new']),archived_replays=len(replay['archived'])))
    print(json.dumps(results,indent=2))
if __name__=='__main__': main()
