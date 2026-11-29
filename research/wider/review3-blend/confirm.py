"""Confirm fixed-weight endpoint reuse, keeping the exact original cut and shot ledger."""
from concurrent.futures import ProcessPoolExecutor
import argparse
import json
import sys
from design import HERE,WIDE,LOCK,digest,dump,terms
sys.path.insert(0,str(WIDE/'joint-confirmation'))
from evaluate import score

def run(job):
    w,seed,weight=job
    # Negative CX ceiling disables the pilot for every circuit. No branch spends pilot shots.
    r=score((w,seed,12000,256,0,-1))
    assert r['pilot_shots']==0
    h,a=terms(r)
    gap=-weight*h+weight*weight*a/2
    mu=r['direct_means'][0]; n=r.get('mag_full',12000); ref=r['ideal'][0]
    if r['feasible']:
        c=r['cut_means'][0]; vc=r['separate_var'][0]; vd=(1-mu*mu)/n
        variance=(1-weight)**2*vc+weight**2*vd
        sqbias=((1-weight)*c+weight*mu-ref)**2
        magrisk=(r['direct_means'][1]-r['ideal'][1])**2+r['joint_mag_var']
        blend=(sqbias+variance+magrisk)/2
        assert sum(r['full_ledger'])==12000 and sum(r['full_ledger'][i] for i in r['mag_indices'])==n
    else:
        blend=r['direct']
    assert abs(blend-r['joint']-gap)<1e-12
    return dict(width=w,seed=seed,feasible=r['feasible'],weight=weight,joint=r['joint'],blend=blend,
                gap=gap,h=h,a=a,mag_shots=n,direct=r['direct'],physical_shots=12000,
                direct_mean=mu,ideal_endpoint=ref,cut_mean=r['cut_means'][0] if r['feasible'] else None,
                cut_var=r['separate_var'][0] if r['feasible'] else None)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--workers',type=int,default=8);args=p.parse_args()
    d=json.loads(LOCK.read_text())
    jobs=[(int(w),s,d['weights'][w]) for w,ss in d['seeds'].items() for s in ss]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        rows=[]
        for i,r in enumerate(pool.map(run,jobs),1):
            rows.append(r)
            if i%32==0: print(i,len(jobs),flush=True)
    dump(HERE/'holdout.json',dict(design_sha256=digest(LOCK),cases=rows))
