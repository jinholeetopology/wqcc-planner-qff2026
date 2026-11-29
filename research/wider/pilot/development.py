"""Diagnose previous losses, reproduce development screening and freeze an unused seed panel."""
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.stats import binom

HERE = Path(__file__).resolve().parent
WIDE = HERE.parent
BUDGET = 12000


def save(name, value):
    (HERE / name).write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')


def diagnostic(r):
    c, d = r['matched'], r['direct']
    vat = np.subtract(c['variance'], d['variance'])
    return dict(seed=r['seed'], loss=c['mse'] > d['mse'], gain=c['bias_gain'], price=c['variance_cost'],
                gap=c['mse']-d['mse'], primary_variance_price=vat[0], mag_variance_price=vat[1],
                mag_bias_difference=c['bias'][1]-d['bias'][1], direct_bias=abs(d['bias'][0]),
                cut_bias=abs(c['bias'][0]), direct_zz=d['mean'][0], direct_cx=sum(d['edge_cx'].values()),
                crossings=c['crossing_gates'], classes=c['classes'])


def main():
    archives = ['native-results.json', 'native-confirmation.json']
    early, later = [json.loads((WIDE / name).read_text())['cases'] for name in archives]
    rows = [r for r in early + later if r.get('matched', {}).get('feasible')]
    six = [diagnostic(r) for r in later if r['width'] == 6]
    by_sign = {}
    for loss in (True, False):
        part = [r for r in six if r['loss'] == loss]
        by_sign['loss' if loss else 'win'] = {
            'count': len(part), 'crossings': dict(Counter(r['crossings'] for r in part)),
            'summary': {k: dict(mean=float(np.mean(v)), median=float(np.median(v)),
                                minimum=float(min(v)), maximum=float(max(v)))
                        for k in part[0] if k not in ('seed','loss')
                        for v in [[r[k] for r in part]]}}
    save('loss-diagnosis.json', dict(cases=six, groups=by_sign))

    widths = {}
    grid = {}
    for w, cx_max in [(6,7), (8,8)]:
        gated = [r for r in rows if r['width'] == w and sum(r['direct']['edge_cx'].values()) <= cx_max]
        candidates = []
        for m in (64,128,256):
            for percent in range(20,45,2):
                k = (100+percent)*m // 200
                total = 0.
                for r in gated:
                    d, c = r['direct'], r['matched']
                    q = binom.cdf(k,m,(1+d['mean'][0])/2)
                    # First-order variance scaling for development only. The test
                    # incurs the actual integer-ledger variance at both budgets.
                    predicted_price = (q*np.mean(d['variance']) + (1-q)*np.mean(c['variance']))*m/(BUDGET-m)
                    total += q*(d['mse']-c['mse']) + predicted_price
                candidates.append(dict(pilot=m,threshold_percent=percent,count_cutoff=k,
                                       total_predicted_gap=total))
        grid[str(w)] = candidates
        # Select the pilot size on the six-qubit development losses. Transfer its size to eight.
        if w == 6:
            pilot = min(candidates, key=lambda c:c['total_predicted_gap'])['pilot']
        best = min((c for c in candidates if c['pilot']==pilot),key=lambda c:c['total_predicted_gap'])
        widths[str(w)] = dict(cx_max=cx_max,pilot=pilot,direct_if_positive_at_most=best['count_cutoff'],
                              nominal_threshold_percent=best['threshold_percent'],development_cases=len(gated),
                              participate_if_development_profitable=bool(best['total_predicted_gap']<0))
    save('development-grid.json',grid)
    prior = {r['seed'] for r in early+later}
    used = set(prior)
    for w, stream in zip((6,8),np.random.SeedSequence(2026112997).spawn(2),strict=True):
        rng = np.random.default_rng(stream)
        seeds=[]
        while len(seeds)<256:
            s=int(rng.integers(1,2**31))
            if s not in used:
                seeds.append(s)
                used.add(s)
        widths[str(w)]['seeds']=seeds
    frozen=dict(budget=BUDGET, widths=widths, draw='SeedSequence(2026112997).spawn(2), unique uniform integers from [1,2^31), exclude archived native seeds.',
        inputs_sha256={n:sha256((WIDE/n).read_bytes()).hexdigest() for n in archives+['native-design.json','native.py','selector.py','../extension/c2_reuse.py']},
        primary='Each width independently. Infeasible -> direct; cap-32 signed certificates at full B -> certified action; if unresolved and compiled direct CX count exceeds cutoff -> graph cut. Otherwise sample endpoint ZZ on m fresh all-Z records, choose direct iff positive count <= fitted cutoff. Discard paid pilots on both branches. Trim cut counts proportionally to their removable slack above the common degree floor by largest fractional remainder, ties in stream order. Each main record independent.',
        comparison='Equal-weight two-target finite-shot MSE vs existing always-feasible graph-matched rule. Report both widths, exact integration over the binomial gate, paired seed means and 97.5% t intervals by width (approximate simultaneous 95%); percentile bootstrap sensitivity using 19999 circuit resamples, seed 2026113050+w. No refitting.',
        secondary='Full shared direct, original cap-32 direct-on-unresolved certificate, certificate with graph default, leave gated candidates all direct without a pilot, development-profit guard, matched-frequency blind rerouting within queried circuits, and perfect-action budget bounds.',
        sampled='One independent Aer pilot on every queried seed. End-to-end independent raw-shot pilot policy and graph control for first 8 holdout seeds per width and first 4 queried seeds per width, union. SeedSequence([369812,width,circuit_seed,stage]) for distinct pilots, cut/control/main records.',
        dev_scope='24+40 previously evaluated circuits per width for mechanism/threshold design. Approximate pooled-variance scaling in selection grid only. No fresh outcomes used in design.')
    save('design.json',frozen)
    print({w:{k:v for k,v in s.items() if k!='seeds'} for w,s in widths.items()})

if __name__=='__main__':
    main()
