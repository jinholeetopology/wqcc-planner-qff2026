"""Best possible empirical finite-panel risk for a policy observing only paid counts and strata."""
from collections import defaultdict
import json
import numpy as np
from scipy.stats import binom
from paid_rule import HERE


def empirical_optimum(rows, by_cx):
    strata=defaultdict(list)
    fixed=0.
    for r in rows:
        if r['route']=='query':
            strata[r['cx'] if by_cx else 'pooled'].append(r)
        else:
            fixed+=r['paid']
    enrolled=sum(len(v) for v in strata.values())
    value=fixed
    keys={}
    for key,group in strata.items():
        sizes={r['pilot_shots'] for r in group}
        assert len(sizes)==1
        size=sizes.pop()
        k=np.arange(size+1)[:,None]
        prob=np.array([(1+r['direct_mean'][0])/2 for r in group])
        likelihood=binom.pmf(k,size,prob)
        assert np.max(np.abs(likelihood.sum(axis=0)-1))<1e-13
        direct=likelihood@np.array([r['direct_main'] for r in group])
        cut=likelihood@np.array([r['cut_main'] for r in group])
        value+=np.minimum(direct,cut).sum()
        chosen=np.flatnonzero(direct<cut).tolist()
        keys[str(key)]={'cases':len(group),'direct_count_intervals':intervals(chosen)}
    risk=float(value/len(rows))
    graph=float(np.mean([r['graph'] for r in rows]))
    position=float(np.mean([r['oracle_main'] for r in rows]))
    deployed=float(np.mean([r['paid'] for r in rows]))
    assert position<=risk+1e-13 and risk<=deployed+1e-13
    return dict(risk=risk,best_minus_graph=risk-graph,queried=enrolled,strata=keys)


def intervals(values):
    segments=[]
    for v in values:
        if segments and v==segments[-1][1]+1:
            segments[-1][1]=v
        else:
            segments.append([v,v])
    return segments


if __name__=='__main__':
    rows=json.loads((HERE/'holdout.json').read_text())['cases']
    output={str(w):{key:empirical_optimum([r for r in rows if r['width']==w],by_cx)
                    for key,by_cx in [('count_only',False),('count_and_cx',True)]} for w in (6,8)}
    (HERE/'count-ceiling.json').write_text(json.dumps(output,indent=2)+'\n')
    print(json.dumps(output,indent=2))
