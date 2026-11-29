"""Confirm one fixed bridge-and-preparation rule on independently drawn circuit seeds."""
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from pathlib import Path
import argparse
import json
from math import fsum

import numpy as np
from scipy.stats import beta

from bridge_experiment import DESIGN as BRIDGE, run_seed

HERE = Path(__file__).resolve().parent
LOCK = HERE / "confirmation-design.json"


def design():
    rngs = np.random.SeedSequence(28071137).spawn(2)
    seeds={str(w):np.random.default_rng(s).integers(1,2**30,size=40).tolist()
           for w,s in zip((6,8),rngs,strict=True)}
    return dict(seeds=seeds, rule="Cut only in the polarized preparation regime with a hot central bridge.",
                budget=12000, profiles=BRIDGE['profiles'], regimes=list(BRIDGE['regimes']),
                sampling="40 independent pseudo-random generator seeds per width, two coupled preparation regimes and five paired maps per seed. Equal weights for the ten profiles for cohort mean risk.",
                outcome="A circuit seed is harmed if any switched profile has cut minus direct MSE above 1e-10. One prespecified rule. Two widths. One-sided Clopper-Pearson with tail 0.025 per width. Target 0.10.",
                timing="Follow-up confirmation, designed after the six-seed-per-width experiment. No rule or parameter selection on these 80 seeds.")


def write_lock(obj):
    s=json.dumps(obj,indent=2)+'\n'
    if LOCK.exists() and LOCK.read_text()!=s:
        raise RuntimeError("Existing confirmation design differs.")
    LOCK.write_text(s)


def allowed(row):
    return row['regime']=='polarized' and row['profile'].startswith('bridge_')


def score(rows,width):
    values=[r for r in rows if r['width']==width]
    seeds=sorted({r['seed'] for r in values})
    gaps=[max(r['gap'] for r in values if r['seed']==s and allowed(r)) for s in seeds]
    j=sum(g>1e-10 for g in gaps)
    n=len(seeds)
    chosen=[r for r in values if allowed(r)]
    direct=fsum(r['direct_mse'] for r in values)/len(values)
    rule=fsum(r['cut_mse'] if allowed(r) else r['direct_mse'] for r in values)/len(values)
    return dict(seeds=n,profiles=len(values),switched_profiles=len(chosen),harmful_seed_clusters=j,
                simultaneous_upper=float(beta.ppf(.975,j+1,n-j)) if j<n else 1.,
                harmful_switched_profiles=sum(r['gap']>1e-10 for r in chosen),
                strict_cut_wins_all=sum(r['gap'] < -1e-10 for r in values),
                strict_cut_wins_outside_rule=sum(r['gap'] < -1e-10 for r in values if not allowed(r)),
                smallest_switched_gain=-max(gaps), direct=direct,policy=rule,
                cut=fsum(r['cut_mse'] for r in values)/len(values))


def run(job):
    w,s,regime=job
    output=run_seed(w,s,regime,False)
    return [dict(width=w,seed=s,regime=regime,profile=r['profile'],direct_mse=r['direct']['mse'],
                 cut_mse=r['cut']['mse'],gap=r['gap']) for r in output['rows']]


def main(workers):
    plan=design()
    write_lock(plan)
    jobs=[(int(w),s,r) for w,ss in plan['seeds'].items() for s in ss for r in plan['regimes']]
    assert len(set(s for w,seeds in plan['seeds'].items() for s in seeds))==80
    assert not set(s for w,s,r in jobs).intersection(BRIDGE['seeds'])
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows=[]
        for i,result in enumerate(pool.map(run,jobs),1):
            rows.extend(result)
            if i%20==0: print('completed',i,'of',len(jobs),flush=True)
    summary={w:score(rows,w) for w in (6,8)}
    print(summary,flush=True)
    out=dict(design_sha256=sha256(LOCK.read_bytes()).hexdigest(),by_width=summary,profiles=rows)
    (HERE/'confirmation-results.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--workers',type=int,default=3)
    main(p.parse_args().workers)
