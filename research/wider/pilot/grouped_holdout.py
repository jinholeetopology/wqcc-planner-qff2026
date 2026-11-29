"""Secondary factorial reanalysis after scoring the preregistered pilot. No routing refit."""
from concurrent.futures import ProcessPoolExecutor
from math import fsum
import json
import numpy as np
from scipy.stats import t

from paid_rule import HERE, native, build_inputs


def compute(r):
    direct=r['direct_full']
    if 'full_ledger' not in r:
        return dict(seed=r['seed'],width=r['width'],group_graph=direct,group_paid=direct)
    w=r['width']
    req,_,_,_,_,cut=build_inputs((w,r['seed'],{},12000))
    streams,polys,full=cut
    assert full.tolist()==r['full_ledger']
    secondary={word[0] for c,word in polys[1] if c}
    assert all(len(word)==1 and abs(c-1/w)<1e-14 for c,word in polys[1] if c)
    assert len(secondary)==w and not secondary.intersection(g for _,word in polys[0] for g in word)
    ev=native.Evaluator(req.base.hardware,w)
    mu={i:ev.expectation(streams[i]) for i in secondary}
    mean=fsum(mu.values())/w
    assert abs(mean-r['cut_mean'][1])<1e-12
    old_bias=(mean-r['ideal'][1])**2
    new_bias=(r['direct_mean'][1]-r['ideal'][1])**2
    def replacement(ledger,baseline_risk):
        old_var=fsum((1-mu[i]**2)/ledger[i] for i in secondary)/w**2
        n=sum(int(ledger[i]) for i in secondary)
        new_var=12000*r['direct_variance'][1]/n
        return baseline_risk+(new_bias+new_var-old_bias-old_var)/2, n, old_var
    fullrisk,nfull,vfull=replacement(full,r['cut_full'])
    assert abs(vfull-r['cut_variance'][1])<1e-12
    mainrisk,nmain,_=replacement(r['main_ledger'],r['cut_main'])
    q=r['prob_direct']
    paid=q*r['direct_main']+(1-q)*mainrisk
    return dict(seed=r['seed'],width=w,mag_full=nfull,mag_main=nmain,group_graph=float(fullrisk),
                group_paid=float(paid),group_cut_main=float(mainrisk))


if __name__=='__main__':
    rows=json.loads((HERE/'holdout.json').read_text())['cases']
    with ProcessPoolExecutor(max_workers=6) as pool:
        result=[]
        for i,r in enumerate(pool.map(compute,rows),1):
            result.append(r)
            if i%64==0: print(i,flush=True)
    summary={}
    for w in (6,8):
        pairs=[(r,v) for r,v in zip(rows,result,strict=True) if r['width']==w]
        assert all(r['seed']==v['seed'] for r,v in pairs)
        vals={k:np.array([v[k] for _,v in pairs]) for k in ('group_graph','group_paid')}
        base=np.array([r['graph'] for r,_ in pairs])
        gap=vals['group_paid']-vals['group_graph']
        se=gap.std(ddof=1)/np.sqrt(len(gap))
        summary[str(w)]={**{k:float(a.mean()) for k,a in vals.items()},
            'regrouped_graph_minus_original':float(np.mean(vals['group_graph']-base)),
            'regrouped_paid_minus_regrouped_graph':float(gap.mean()),
            'exploratory_paired_t975':(gap.mean()+np.array([-1,1])*t.ppf(.9875,len(gap)-1)*se).tolist(),
            'feasible':sum('mag_full' in v for _,v in pairs),
            'regrouping_lowers_full_cut':int(np.sum(vals['group_graph']<base-1e-12)),
            'rescued_graph_losses':sum(r['graph']>r['direct_full']>v['group_graph'] for r,v in pairs)}
    (HERE/'grouped-holdout.json').write_text(json.dumps(dict(summary=summary,cases=result),indent=2)+'\n')
    print(summary)
