"""Independent random-seed confirmation of the frozen native modular policies."""
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import sha256
import json
from itertools import combinations
from math import comb, fsum, sqrt
import os
from statistics import stdev

from native import DESIGN, HERE, NAMES, RESULTS, case_result, summarize

FROZEN = HERE / 'native-confirmation-design.json'


def batch_stats(rows, action):
    result = summarize(rows, action)
    difference = [r[action]['mse_with_fallback']-r['direct']['mse'] for r in rows]
    result['paired_se'] = stdev(difference) / sqrt(len(rows))
    return result


def four_seed_diagnostic(rows):
    """Enumerate the original policy's gaps on all distinct four-seed subpanels."""
    gaps = [r['workbook']['mse_with_fallback']-r['direct']['mse'] for r in rows if r['width']==6]
    losses = ties = 0
    for sample in combinations(gaps,4):
        gap = fsum(sample)/4
        losses += gap>1e-12
        ties += abs(gap)<=1e-12
    n = comb(len(gaps),4)
    fallback = sum(not r['workbook']['feasible'] for r in rows if r['width']==6)
    return dict(subsets=n,cut_higher=losses,numerical_ties=ties,all_fallback=comb(fallback,4),
                cut_lower=n-losses-ties,threshold=1e-12)


def main():
    config = json.loads(FROZEN.read_text())
    assert config['native_design_sha256'] == sha256(DESIGN.read_bytes()).hexdigest()
    assert config['evaluator_sha256'] == sha256((HERE/'native.py').read_bytes()).hexdigest()
    native = json.loads(DESIGN.read_text())
    suite = json.loads((RESULTS/'validation/suite/manifest.json').read_text())
    spec = next(s for s in suite['provenance']['specifications'] if s['case_id']==native['template'])
    cases = [(int(width),s) for width,seeds in config['seeds'].items() for s in seeds]
    results = {}
    with ProcessPoolExecutor(max_workers=int(os.environ.get('WQCC_NATIVE_WORKERS','4'))) as pool:
        # 'fresh' evaluates both previously fixed partitions for each independently drawn seed.
        jobs = {pool.submit(case_result,spec,seed,width,'fresh',native):(width,seed) for width,seed in cases}
        for finished in as_completed(jobs):
            width,seed = jobs[finished]
            row = finished.result()
            row['cohort'] = 'confirmation'
            results[width,seed] = row
            print(width,seed,row['workbook']['feasible'],row['matched']['feasible'],flush=True)
    records = [results[c] for c in cases]
    original = json.loads((HERE/'native-results.json').read_text())['cases']
    summary = {}
    for width in (6,8):
        first = [r for r in original if r['cohort']=='fresh' and r['width']==width]
        held_out = [r for r in records if r['width']==width]
        assert len(held_out)==40 and len(first)==24
        for action in ('workbook','matched'):
            summary[f'{width}-{action}'] = {
                'original':batch_stats(first,action),'confirmation':batch_stats(held_out,action)}
    result = dict(design_sha256=sha256(FROZEN.read_bytes()).hexdigest(),targets=NAMES,
                  summary=summary,four_seed_diagnostic=four_seed_diagnostic(records),cases=records)
    (HERE/'native-confirmation.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps(summary,indent=2))


if __name__=='__main__':
    main()
