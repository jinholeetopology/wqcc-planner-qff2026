"""Fit the conservative cutoff on the previous regrouped panel and freeze a new seed draw."""
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.stats import binom

HERE=Path(__file__).resolve().parent
WIDE=HERE.parent
TRAIN=WIDE/'pilot'


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def dump(path,data):
    path.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')


def design():
    files=[TRAIN/'holdout.json',TRAIN/'grouped-holdout.json',WIDE/'native-results.json',
           WIDE/'native-confirmation.json',WIDE/'native-design.json',WIDE/'native.py',
           TRAIN/'paid_rule.py',WIDE.parent/'extension/c2_reuse.py']
    rows=json.loads(files[0].read_text())['cases']
    joint=json.loads(files[1].read_text())['cases']
    assert all((a['seed'],a['width'])==(b['seed'],b['width']) for a,b in zip(rows,joint,strict=True))
    six=[(a,b) for a,b in zip(rows,joint,strict=True) if a['width']==6]
    assert all((a['route']=='query')==(a['cx']<=7 and 'mag_full' in b) for a,b in six)
    pooled=[(a,b) for a,b in six if a['route']=='query']
    p=np.array([(1+a['direct_mean'][0])/2 for a,b in pooled])
    direct=np.array([a['direct_main'] for a,b in pooled])
    cut=np.array([b['group_cut_main'] for a,b in pooled])
    base=np.array([b['group_graph'] for a,b in pooled])
    grid={}
    for k in range(-1,179):
        q=binom.cdf(k,256,p)
        grid[k]=float(np.sum(cut-base+q*(direct-cut))/len(six))
    best=min(grid,key=lambda k:(grid[k],k))
    prior={r['seed'] for path in files[:4] for r in json.loads(path.read_text())['cases']}
    rngs=np.random.SeedSequence(202611300871).spawn(2)
    locked={}
    for w,n,stream in zip((6,8),(1024,256),rngs,strict=True):
        rng=np.random.default_rng(stream)
        batch=[]
        while len(batch)<n:
            seed=int(rng.integers(1,2**31))
            if seed not in prior:
                prior.add(seed)
                batch.append(seed)
        locked[str(w)]=batch
    return dict(training_sha256={str(p.relative_to(WIDE.parent)):digest(p) for p in files},
                sampling='Two NumPy SeedSequence(202611300871) child streams for widths 6,8; distinct seeds sampled uniformly without replacement from [1,2^31), excluding all archived native circuit seeds. No stopping based on outcomes.',
                seeds=locked,budget=12000,pilot_shots=256,cutoff=best,previous_cutoff=179,gate_cx_max=7,
                training_grid_mean_paid_minus_joint=grid,training_cases=len(six),training_queried=len(pooled),
                arms='Separate graph cut and joint-magnetization graph cut without pilots (both widths). Shared direct for infeasible cuts. Identical endpoint estimator, partition, class allocations and noise laws. Additional paid grouped rule only at width six on feasible circuits with compiled direct CX <=7. No preliminary certificate. Return to shared direct iff pilot ZZ positive count <= cutoff; otherwise serve grouped graph cut. Discard pilots and use independent 11744 main shots. Integer cut ledgers trimmed by the archived proportional slack rule.',
                inference='Three primary paired circuit-mean MSE contrasts: joint minus separate at six and eight, and conservative paid minus no-pilot joint at six. All drawn circuits, including fallbacks. Two-sided Bonferroni 95% family t intervals (98 1/3% marginal); secondary percentile bootstrap of circuit seeds 19999 draws, stream 676251+width. Negative contrast favors first named rule. No retuning.',
                sampling_check='One independent Aer pilot per queried circuit. End-to-end sampled measurements on first four feasible seeds per width, first two eight-qubit fallbacks, and first six-qubit sampled direct-return query and first sampled cut-return query if available. One serving run per applicable arm; replay selection is an implementation check and excluded from primary inference.')


if __name__=='__main__':
    out=HERE/'design.json'
    frozen=design()
    if out.exists() and json.loads(out.read_text())!=json.loads(json.dumps(frozen)):
        raise ValueError('A different frozen design is already present')
    dump(out,frozen)
    print(frozen['cutoff'],digest(out))
