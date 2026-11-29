"""Independent diagnostics for the switching identity and retrospective reference sensitivity."""
from collections import defaultdict
from fractions import Fraction
from itertools import product
import json
from math import comb, fsum, log, sqrt
from pathlib import Path
from statistics import median

import numpy as np

HERE = Path(__file__).resolve().parent
RADII = (0.01, 0.025, 0.05)


def squared_interval_gap(cut, direct, reference):
    """Exact scalar gap bounds on a rectangle of mean and reference values."""
    def distances(interval, y):
        lo, hi = interval
        return (max(lo-y, 0, y-hi)**2, max((lo-y)**2, (hi-y)**2))
    lower, upper = [], []
    for y in reference:
        clo, chi = distances(cut, y)
        dlo, dhi = distances(direct, y)
        lower.append(clo-dhi)
        upper.append(chi-dlo)
    return min(lower), max(upper)


def sensitivity(direct, cut, ideal):
    """Radius refers to a mathematical perturbation of the held-out evaluator label."""
    dims = len(ideal)
    shifts = [c-d for c, d in zip(cut['mean'], direct['mean'], strict=True)]
    bias_gain = fsum(s*(2*(y-d)-s) for s,y,d in zip(shifts,ideal,direct['mean'],strict=True))/dims
    penalty = fsum(c-d for c,d in zip(cut['variance'],direct['variance'],strict=True))/dims
    gap = penalty - bias_gain
    assert abs(gap - (cut['mse']-direct['mse'])) < 5e-10
    slope = 2*fsum(abs(s) for s in shifts)/dims
    center = 'cut' if gap < 0 else 'direct' if gap > 0 else 'tie'
    return dict(gap=gap, bias_gain=bias_gain, variance_penalty=penalty, direction=center,
                slope=slope, critical_radius=abs(gap)/slope if slope else None,
                robust={str(r):abs(gap)>r*slope for r in RADII})


def summarize(rows):
    groups = defaultdict(list)
    for row in rows:
        tags = [str(row['width']), row['source'], row['candidate']]
        groups['/'.join(tags)].append(row)
        if row['source']=='bridge':
            regime = 'polarized/hot-bridge' if row['regime']=='polarized' and row['profile'].startswith('bridge_') else 'other'
            groups['/'.join(tags+[regime])].append(row)
    out = {}
    for key, group in groups.items():
        rr = [x['critical_radius'] for x in group if x['critical_radius'] is not None]
        out[key] = dict(count=len(group), cuts=sum(x['direction']=='cut' for x in group),
                        min_radius=min(rr) if rr else None, median_radius=median(rr) if rr else None,
                        max_radius=max(rr) if rr else None,
                        retain={str(r):sum(x['robust'][str(r)] for x in group) for r in RADII})
    return out


def load_panel():
    bridge = json.loads((HERE/'bridge-results.json').read_text())['rows']
    rows = []
    for r in bridge:
        tags = {k:r[k] for k in ('width','seed','regime','profile')}
        rows.append(dict(source='bridge',candidate='structured',**tags,
                         **sensitivity(r['direct'],r['cut'],r['ideal'])))
    native = json.loads((HERE/'native-results.json').read_text())['cases']
    for r in native:
        for name in ('matched','workbook'):
            if name in r and r[name]['feasible']:
                rows.append(dict(source=r['cohort'],candidate=name,seed=r['seed'],width=r['width'],
                                 **sensitivity(r['direct'],r[name],r['ideal'])))
    return rows


def probability_positive(m):
    return (1+m)/2


def power2(k, n):
    return (Fraction((2*k-n)**2-n, n*(n-1)))


def exact_pilot_example():
    """Exact sum over every pilot count; strata use direct and independent product signs."""
    F = Fraction
    ms = [F(3,5),F(3,5),F(33,100)]
    y = F(2,5)
    pilot = 8
    total = 12000
    main = total - len(ms)*pilot
    half = main//2
    def second(mu,n):
        return mu*mu+(1-mu*mu)/n
    direct = second(ms[2],main)-2*y*ms[2]+y*y
    direct_full = second(ms[2],total)-2*y*ms[2]+y*y
    cut = second(ms[0],half)*second(ms[1],half)-2*y*ms[0]*ms[1]+y*y
    raw = list(product(range(pilot+1),repeat=len(ms)))
    probs, first, degree2 = [], [], []
    for m in ms:
        q = probability_positive(m)
        probs.append([comb(pilot,k)*q**k*(1-q)**(pilot-k) for k in range(pilot+1)])
        first.append([F(2*k-pilot,pilot) for k in range(pilot+1)])
        degree2.append([power2(k,pilot) for k in range(pilot+1)])
    def u_q(g,k,n):
        return F(1,n)+(1-F(1,n))*degree2[g][k]
    estimates = []
    for a,b,d in raw:
        weights = probs[0][a]*probs[1][b]*probs[2][d]
        gap = (u_q(0,a,half)*u_q(1,b,half)-2*y*first[0][a]*first[1][b]
               -u_q(2,d,main)+2*y*first[2][d])
        estimates.append((weights,gap))
    expected = sum(p*g for p,g in estimates)
    assert expected == cut-direct and sum(p for p,_ in estimates)==1
    decision = sum(p for p,g in estimates if g<0)
    variance = sum(p*(g-expected)**2 for p,g in estimates)
    # Per-coordinate sums |coefficient| times degree in the scalar pilot polynomial.
    a = 1-F(1,half)
    slopes = (2*a+2*y, 2*a+2*y, 2*(1-F(1,main))+2*y)
    tail = sqrt(2*log(20)*sum(float(l*l)/pilot for l in slopes))
    certified = sum(p for p,g in estimates if float(g)+tail < 0)
    return dict(sign_means=list(map(str,ms)), ideal=str(y),pilot_per_stream=pilot,main_shots=main,
                pilot_count_triples=len(estimates), mean_estimate_exact=str(expected), gap=float(expected),
                gap_estimator_sd=sqrt(float(variance)), naive_switch_probability=float(decision),
                bound_radius=tail, certified_switch_probability=float(certified),
                direct_full=float(direct_full),direct_after_pilot=float(direct),cut_after_pilot=float(cut),
                naive_policy=float(decision*cut+(1-decision)*direct),
                certified_policy=float(certified*cut+(1-certified)*direct))


def check_rectangles():
    F = Fraction
    grid = [F(j,4) for j in range(-4,5)]
    intervals = [(lo,hi) for lo in grid for hi in grid if lo<=hi]
    rng = np.random.default_rng(218551)
    for _ in range(256):
        c,d,y=(intervals[i] for i in rng.integers(0,len(intervals),size=3))
        values=[(v-w)**2-(u-w)**2 for v in grid if c[0]<=v<=c[1]
                for u in grid if d[0]<=u<=d[1] for w in grid if y[0]<=w<=y[1]]
        assert squared_interval_gap(c,d,y)==(min(values),max(values))
    return len(grid),256


def write_results():
    rows = load_panel()
    result = dict(reference_radii=RADII, archive_note='Sensitivity centers are the evaluator ideals.',
                  rectangle_verification=check_rectangles(), pilot_example=exact_pilot_example(),
                  summaries=summarize(rows), rows=rows)
    (HERE/'theory-results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='rows'},indent=2))


if __name__=='__main__':
    write_results()
