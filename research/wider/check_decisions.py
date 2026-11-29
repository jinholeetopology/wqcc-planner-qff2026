"""Join frozen decisions to independently generated labels and verify the gap enclosures."""
from collections import Counter
from hashlib import sha256
from math import fsum
from pathlib import Path
from statistics import median
import json

HERE = Path(__file__).resolve().parent

def load(name):
    return json.loads((HERE/name).read_text())

def key(r):
    return tuple(r[k] for k in ('width','seed','regime','profile'))

def audit(rows):
    counts=Counter(r['status'] for r in rows)
    margins=[]
    for r in rows:
        if r['status']=='infeasible':
            continue
        true_gap=r['cut']-r['direct']
        margins.append(max(0.,r['lower']-true_gap,true_gap-r['upper']))
        assert (r['status']!='cut' or true_gap<0) and (r['status']!='direct' or true_gap>0)
    assert max(margins,default=0.)<1e-9
    return dict(counts=dict(counts),included=len(rows),worst_interval_violation=max(margins,default=0.),
                mean_cut_with_fallback=fsum(r['cut'] for r in rows)/len(rows),
                direct=fsum(r['direct'] for r in rows)/len(rows),
                policy=fsum(r['cut'] if r['status']=='cut' else r['direct'] for r in rows)/len(rows),
                oracle=fsum(min(r['cut'],r['direct']) for r in rows)/len(rows),
                median_interval_width=median([r['upper']-r['lower'] for r in rows if r['status']!='infeasible']))

def main():
    match={key(r):r for r in load('bridge-results.json')['rows']}
    predicted=load('selector-results.json')
    assert predicted['design_sha256']==sha256((HERE/'selector-design.json').read_bytes()).hexdigest()
    assert predicted['bridge_sha256']==sha256((HERE/'bridge-design.json').read_bytes()).hexdigest()
    bridge=[]
    for r in predicted['rows']:
        t=match[key(r)]
        bridge.append(dict(**r,direct=t['direct']['mse'],cut=t['cut']['mse']))
    table={'bridge':bridge}
    native_source=load('native-results.json')
    truth={(r['width'],r['seed']):r for r in native_source['cases'] if r['cohort']=='fresh'}
    native=[]
    for r in load('native-selector-results.json'):
        w,s=r['width'],r['seed']
        source=truth[w,s]
        m=source['matched']; direct=source['direct']['mse']
        assert bool(r['results'])==m['feasible']
        if m['feasible']:
            native.extend(dict(**v,width=w,seed=s,direct=direct,cut=m['mse']) for v in r['results'])
        else:
            native.extend(dict(width=w,seed=s,cap=k,status='infeasible',direct=direct,cut=direct)
                          for k in (8,32,128))
    table['native']=native
    by_cohort={}
    for k,rows in table.items():
        by_cohort[k]={f'{w}-{cap}':audit([r for r in rows if r['width']==w and r['cap']==cap])
                      for w in (6,8) for cap in (8,32,128)}
    stability={}
    for w in (6,8):
        cases=[r for (width,s),r in truth.items() if width==w]
        gaps=[r['matched']['mse_with_fallback']-r['direct']['mse'] for r in cases]
        leave_one_out=[(fsum(gaps)-g)/(len(gaps)-1) for g in gaps]
        stability[w]=dict(min_leave_one_out=min(leave_one_out),max_leave_one_out=max(leave_one_out))
    confirmation=load('confirmation-results.json')
    wrong_map={}
    for w in (6,8):
        subset=[r for r in confirmation['profiles'] if r['width']==w]
        stale=fsum(r['cut_mse'] if r['regime']=='polarized' and r['profile'].startswith('internal_')
                   else r['direct_mse'] for r in subset)/len(subset)
        means=confirmation['by_width'][str(w)]
        alpha, upper=.10, means['simultaneous_upper']
        wrong_map[w]=dict(stale=stale,mean_cost_break_even=(means['direct']-means['policy'])/(stale-means['policy']),
                          worst_case_flip_probability_for_harm_limit=(alpha-upper)/(1-upper))
    out=dict(by_cohort=by_cohort, native_leave_one_out=stability,confirmation_wrong_map=wrong_map)
    (HERE/'decision-audit.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print(json.dumps(out,indent=2))

if __name__=='__main__':
    main()
