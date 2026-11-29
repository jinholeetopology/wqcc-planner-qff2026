"""Full raw-shot replication of the preselected 6- and 8-qubit benchmark."""
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from itertools import product
from math import sqrt
import argparse
import json
import numpy as np

from bridge_experiment import (BUDGET, DESIGN, HARDWARE, HERE, AerSimulator, build_case,
                               estimate, noise_model, observations, parity_sign, rates_for)

CHECK_FILE=HERE/'bridge-aer-design.json'
CHECK=json.loads(CHECK_FILE.read_text())


def read_counts(result,index,count):
    rec=result.get_counts(index).int_outcomes()
    if sum(rec.values())!=count:raise ValueError('Backend shot count mismatch')
    return rec


def execute(panel_seed, width, seed, regime):
    case=build_case(width,seed,regime)
    values=observations(case.target_terms,width)
    grouped=defaultdict(list)
    for stream,n in enumerate(case.ledger):
        grouped[int(n)].append(stream)
    recipe={n:[case.streams[i][0] for i in group] for n,group in grouped.items()}
    outputs=[]
    for h,profile in enumerate(DESIGN['profiles']):
        backend=AerSimulator(method='density_matrix',noise_model=noise_model(rates_for(width,profile))(HARDWARE,width),
                             max_parallel_threads=1)
        for rep in range(CHECK['replicates']):
            backend_seeds=np.random.SeedSequence([CHECK['master_aer_seed'],panel_seed,h,rep]).generate_state(1+len(grouped))
            direct=backend.run(case.direct,shots=BUDGET,seed_simulator=int(backend_seeds[0])).result()
            if not direct.success:raise RuntimeError(direct.status)
            direct_counts=read_counts(direct,0,BUDGET)
            direct_hat=sum(k*values[bits] for bits,k in direct_counts.items())/BUDGET
            plus=np.zeros(len(case.streams),dtype=int)
            for (n,group),job_seed in zip(grouped.items(),backend_seeds[1:],strict=True):
                measurements=backend.run(recipe[n],shots=n,seed_simulator=int(job_seed)).result()
                if not measurements.success:raise RuntimeError(measurements.status)
                for k,i in enumerate(group):
                    records=read_counts(measurements,k,n)
                    mask=case.streams[i][1]
                    plus[i]=sum(count for bits,count in records.items() if parity_sign(bits,mask)==1)
            cut_hat=estimate(case.polynomials,plus,case.ledger)
            outputs.append(dict(width=width,seed=seed,regime=regime,profile=profile,replicate=rep,
                                direct_counts=direct_counts,cut_positive=plus.tolist(),
                                direct_estimates=direct_hat.tolist(),cut_estimates=cut_hat.tolist()))
    return outputs


def stats(records,reference,choose):
    by_rep=defaultdict(list)
    for r in records:
        truth=reference[r['width'],r['seed'],r['regime'],r['profile']]
        a=r['cut_estimates'] if choose(r) else r['direct_estimates']
        by_rep[r['replicate']].append(float(np.mean(np.square(np.asarray(a)-truth))))
    per_rep=[float(np.mean(values)) for values in by_rep.values()]
    return dict(mean_mse=float(np.mean(per_rep)),repeat_mcse=float(np.std(per_rep,ddof=1)/sqrt(len(per_rep))),
                means_by_repetition=per_rep)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=3)
    args=parser.parse_args()
    whole=json.loads((HERE/'bridge-results.json').read_text())
    ref={(row['width'],row['seed'],row['regime'],row['profile']):row['ideal'] for row in whole['rows']}
    circuits=list(product(DESIGN['widths'],DESIGN['seeds'],DESIGN['regimes']))
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures=[pool.submit(execute,i,*params) for i,params in enumerate(circuits)]
        raw=[]
        for j,f in zip(circuits,futures,strict=True):
            raw+=f.result()
            print(j,flush=True)
    policies=dict(direct=lambda r:False,cut=lambda r:True,
                  hot_bridge=lambda r:r['profile'].startswith('bridge_'),
                  hot_polarized=lambda r:r['profile'].startswith('bridge_') and r['regime']=='polarized')
    summary={k:stats(raw,ref,p) for k,p in policies.items()}
    stratified=[]
    for width,regime,profile in product(DESIGN['widths'],DESIGN['regimes'],DESIGN['profiles']):
        subset=[r for r in raw if (r['width'],r['regime'],r['profile'])==(width,regime,profile)]
        stratified.append(dict(width=width,regime=regime,profile=profile,
                               direct=stats(subset,ref,policies['direct']),cut=stats(subset,ref,policies['cut'])))
    result=dict(design_sha256=sha256(CHECK_FILE.read_bytes()).hexdigest(),shot_pairs=len(raw),
                physical_shots_total=2*BUDGET*len(raw),physical_shots_per_arm_per_rep=BUDGET,
                by_policy=summary,by_stratum=stratified,raw=raw)
    (HERE/'bridge-aer.json').write_text(json.dumps(result,separators=(',',':'))+'\n')
    print(summary,flush=True)


if __name__=='__main__':
    main()
