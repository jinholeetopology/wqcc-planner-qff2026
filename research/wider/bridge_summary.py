"""Summaries, frozen guards, and continuous single-channel calibration checks."""
from collections import defaultdict
import itertools
import math
import json
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
BUDGET=12000


def summarize(rows):
    return dict(cases=len(rows),wins=sum(r['gap']<0 for r in rows),
                direct=float(np.mean([r['direct']['mse'] for r in rows])),
                cut=float(np.mean([r['cut']['mse'] for r in rows])),
                squared_bias_gain=float(np.mean([np.square(r['direct']['bias'])-np.square(r['cut']['bias']) for r in rows])),
                variance_cost=float(np.mean([np.array(r['cut']['variance'])-r['direct']['variance'] for r in rows])))


def threshold(rows):
    controls={r['profile']:r for r in rows}
    low,mid,high=(controls[k] for k in ('uniform_low','bridge_056','bridge_120'))
    p0,p1,p2=.003,.056,.120
    reference=np.asarray(low['ideal'])
    def moments(row):
        mu=np.asarray(row['direct']['mean'])
        return mu,mu**2+BUDGET*np.array(row['direct']['variance'])
    m0,s0=moments(low)
    m1,s1=moments(mid)
    m2,s2=moments(high)
    slope=(m1-m0)/(p1-p0)
    second_slope=(s1-s0)/(p1-p0)
    a=float(np.mean((1-1/BUDGET)*slope**2))
    b=float(np.mean(2*slope*(m0-reference)+(second_slope-2*m0*slope)/BUDGET))
    c=-low['gap']
    assert max(abs(controls[k]['cut']['mse']-low['cut']['mse'])
               for k in ('bridge_056','bridge_120'))<1e-12
    check=float(max(np.max(abs(m0+(p2-p0)*slope-m2)), np.max(abs(s0+(p2-p0)*second_slope-s2))))
    assert check<5e-12
    predicted=(a*(p2-p0)+b)*(p2-p0)+c
    assert abs(predicted+high['gap'])<1e-12
    assert a>0
    assert (a*p0-b)*p0+c<0
    unique_root=p0+(-2*c)/(b+math.sqrt(b*b-4*a*c))
    return dict(width=low['width'],seed=low['seed'],regime=low['regime'],p0=p0,
                direct_minus_cut_coefficients=[c,b,a],unique_crossing=unique_root,
                crossing_in_design_range=(0<=unique_root<=p2),third_profile_validation_error=check,
                target_mean_slope=slope.tolist())


def main():
    data=json.loads((HERE/'bridge-results.json').read_text())
    design=json.loads((HERE/'bridge-design.json').read_text())
    rows=data['rows']
    width_regime=lambda r:(r['width'],r['regime'])
    grouping = lambda keys: {k:[r for r in rows if (r['width'],r['regime'],r['profile'])==k] for k in keys}
    summary=[dict(width=k[0],regime=k[1],profile=k[2],**summarize(v))
             for k,v in grouping(itertools.product(design['widths'],design['regimes'],design['profiles'])).items()]
    guards={}
    for name in ('always_direct','always_cut','hot_bridge','hot_polarized','hindsight'):
        def change(r):
            on_bridge=r['profile'].startswith('bridge_')
            return dict(always_direct=False,always_cut=True,hot_bridge=on_bridge,
                        hot_polarized=on_bridge and r['regime']=='polarized',hindsight=r['gap']<0)[name]
        data_by_width={}
        for width in (0,*design['widths']):
            part=[r for r in rows if not width or r['width']==width]
            take=[r for r in part if change(r)]
            losses=[r['cut' if change(r) else 'direct']['mse'] for r in part]
            data_by_width[width]=dict(switches=len(take),harms=sum(r['gap']>0 for r in take),
                                      mean_mse=float(np.mean(losses)),root_risk=math.sqrt(np.mean(losses)))
        guards[name]=data_by_width
    circuits=defaultdict(list)
    for r in rows:circuits[r['width'],r['seed'],r['regime']].append(r)
    thresholds=[threshold(v) for v in circuits.values()]
    result=dict(strata=summary,guards=guards,thresholds=thresholds)
    (HERE/'bridge-summary.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(guards['hot_polarized'],indent=2))
    for pair in itertools.product(design['widths'],design['regimes']):
        roots=[t['unique_crossing'] for t in thresholds if width_regime(t)==pair]
        print(*pair,min(roots),max(roots))
    print('Largest third-profile validation error:',max(t['third_profile_validation_error'] for t in thresholds))


if __name__=='__main__':
    main()
