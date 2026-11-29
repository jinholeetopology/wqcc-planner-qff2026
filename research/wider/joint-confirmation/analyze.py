"""Paired, all-draw estimates and independent ledger and moment identities."""
import json
from math import comb, fsum, sqrt
from statistics import mean

import numpy as np
from scipy.stats import t

from freeze import HERE, WIDE, digest, dump

ALPHA=.05/3


def contrast(differences,rng):
    v=np.asarray(differences,float)
    n=len(v)
    x=float(v.mean())
    se=float(v.std(ddof=1)/sqrt(n))
    width=t.ppf(1-ALPHA/2,n-1)*se
    # Batched resampling bounds memory at the larger width-specific sample.
    draws=[]
    for start in range(0,19999,400):
        ids=rng.integers(0,n,size=(min(400,19999-start),n))
        draws.extend(v[ids].mean(axis=1))
    return dict(gap=x,se=se,simultaneous_t=[x-width,x+width],
                bootstrap=np.quantile(draws,[ALPHA/2,1-ALPHA/2]).tolist(),
                lower=int(sum(v<-1e-12)),tie=int(sum(abs(v)<=1e-12)),higher=int(sum(v>1e-12)))


def summarize(rows,w,d):
    budget=d['budget']
    valid=[r for r in rows if r['feasible']]
    diff=[r['joint']-r['separate'] for r in rows]
    rng=np.random.default_rng(676251+w)
    summary=dict(n=len(rows),feasible=len(valid),fallback=len(rows)-len(valid),
                 means={k:mean(r[k] for r in rows) for k in ('direct','separate','joint')},
                 grouping=contrast(diff,rng))
    summary['grouping']['relative_pct']=100*mean(diff)/summary['means']['separate']
    summary['grouping']['feasible_mean_gap']=mean(r['joint']-r['separate'] for r in valid)
    summary['grouping']['feasible_relative_pct']=100*summary['grouping']['feasible_mean_gap']/mean(r['separate'] for r in valid)
    summary['mechanism']=dict(variance_decreased=sum(r['mag_var_saving']>1e-12 for r in valid),
        bias_overran_variance=sum(r['mag_bias_price']>r['mag_var_saving']+1e-12 for r in valid),
        median_joint_over_separate_mag_variance=float(np.median([r['joint_mag_var']/r['separate_var'][1] for r in valid])),
        variance_saved=sum(r['mag_var_saving'] for r in valid)/len(rows),
        bias_price=sum(r['mag_bias_price'] for r in valid)/len(rows),
        allocation=sum(r['allocation_saving'] for r in valid)/len(rows),
        dependence=sum(r['covariance_saving'] for r in valid)/len(rows),
        marginal=sum(r['marginal_shift'] for r in valid)/len(rows),
        rescued=sum(r['joint']<r['direct']<r['separate'] for r in valid),
        new_losses=sum(r['separate']<r['direct']<r['joint'] for r in valid))
    safe_count=0
    for r in valid:
        b0=abs(r['cut_means'][1]-r['ideal'][1])
        shift=abs(r['direct_means'][1]-r['cut_means'][1])
        safe_count+=r['mag_var_saving']>2*b0*shift+shift**2+1e-12
    summary['mechanism']['sufficient_bound_count']=safe_count
    worst=max(valid,key=lambda r:r['joint']-r['separate'])
    summary['mechanism']['largest_increase_case']={key:worst[key] for key in
        ('seed','mag_bias_price','mag_var_saving','mag_full','separate','joint')}
    if w==6:
        delta=[r['paid']-r['joint'] for r in rows]
        summary['means']['paid']=mean(r['paid'] for r in rows)
        summary['pilot']=contrast(delta,rng)
        query=[r for r in rows if r['query']]
        g=lambda r:r['joint']-r['direct']
        saved=sum(r['q_direct']*max(g(r),0) for r in query)/len(rows)
        lost=sum(r['q_direct']*max(-g(r),0) for r in query)/len(rows)
        debit=sum(r['q_direct']*(r['direct_main']-r['direct'])+
                  (1-r['q_direct'])*(r['joint_main']-r['joint']) for r in query)/len(rows)
        assert abs(mean(delta)+saved-lost-debit)<2e-13
        summary['pilot'].update(relative_pct=100*mean(delta)/summary['means']['joint'],
            queried=len(query),observed_direct=sum(r['observed_branch']=='direct' for r in query),
            expected_direct=sum(r['q_direct'] for r in query),
            baseline_losses=sum(g(r)>1e-12 for r in query),
            saved=saved,lost=lost,debit=debit,
            oracle_main_gap=sum(min(r['direct_main'],r['joint_main'])-r['joint'] for r in query)/len(rows))
    return summary


def check(r,d):
    w=r['width']
    b=d['budget']
    assert r['pilot_shots']+r['main_shots']==b
    assert r['query']==(w==6 and r['feasible'] and r['cx']<=d['gate_cx_max'])
    if not r['feasible']:
        assert r['separate']==r['joint']==r['direct']
        return (0.,0.)
    n,nn=np.array(r['full_ledger']),np.array(r['main_ledger'])
    ids=r['mag_indices']
    assert sum(n)==b and sum(nn)==r['main_shots'] and np.all(nn<=n)
    assert len(set(ids))==w and sum(n[ids])==r['mag_full'] and sum(nn[ids])==r['mag_main']
    raw_s=r['separate_var'][1]-r['joint_mag_var']
    int_gap=(r['mag_bias_price']-raw_s)/2
    residual=abs(int_gap-(r['joint']-r['separate']))
    residual=max(residual,abs(raw_s-r['allocation_saving']-r['covariance_saving']-r['marginal_shift']))
    prob_err=0.
    if r['query']:
        m,k=d['pilot_shots'],d['cutoff']
        p=(1+r['direct_means'][0])/2
        ref=fsum(comb(m,j)*p**j*(1-p)**(m-j) for j in range(k+1))
        prob_err=abs(r['q_direct']-ref)
        assert r['observed_branch']==('direct' if r['pilot_positive']<=k else 'joint')
        full_to_main=r['joint_main']-r['joint']
        proper=full_to_main-ref*(r['joint_main']-r['direct_main'])
        residual=max(residual,abs(r['paid']-r['joint']-proper))
        M=r['main_shots']; z=r['ideal'][0]
        primary=(r['cut_means'][0]-z)**2-(r['direct_means'][0]-z)**2+r['main_endpoint_var']-b*r['direct_variances'][0]/M
        mag=b*r['direct_variances'][1]*(1/r['mag_main']-1/M)
        residual=max(residual,abs(2*(r['joint_main']-r['direct_main'])-primary-mag))
    return residual,prob_err


def main():
    design=json.loads((HERE/'design.json').read_text())
    raw=json.loads((HERE/'holdout.json').read_text())
    assert raw['design_sha256']==digest(HERE/'design.json')
    rows=raw['cases']
    current={r['seed'] for r in rows}
    assert len(current)==len(rows)
    for file in ('pilot/holdout.json','native-results.json','native-confirmation.json'):
        old={r['seed'] for r in json.loads((WIDE/file).read_text())['cases']}
        assert not current.intersection(old)
    residuals=[check(r,design) for r in rows]
    audit=dict(max_risk_identity_residual=max(v[0] for v in residuals),
               max_binomial_discrepancy=max(v[1] for v in residuals))
    assert max(audit.values())<1e-11
    results={}
    for w in (6,8):
        selected=[r for r in rows if r['width']==w]
        assert [r['seed'] for r in selected]==design['seeds'][str(w)]
        results[str(w)]=summarize(selected,w,design)
    dump(HERE/'summary.json',dict(design_sha256=raw['design_sha256'],widths=results,audit=audit))
    print(json.dumps(results,indent=2))


if __name__=='__main__':
    main()
