"""Transfer the unmodified bridge risk-gap certificate to the graph-matched workbook policy."""
from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
from types import SimpleNamespace
import argparse
import json

from selector import HERE, DESIGN, bounds
import native


def score(job):
    width, seed, template = job
    spec=deepcopy(template)
    spec['kwargs'].update(seed=seed,n_qubits=width,max_width=width,module_size=width//2)
    req=native.case_from_spec(spec,shots=DESIGN['budget']).instance
    _,matched,_=native.layout_summaries(req)
    try:
        stream_exp,polys,ledger,info=native.design_cut(req,matched)
    except native.engine.InfeasiblePlan as error:
        return dict(width=width,seed=seed,results=[],reason=str(error))
    circ=req.base.circuit.copy()
    circ.measure_all()
    direct,=native.engine._compile([circ],req.base)
    case=SimpleNamespace(direct=direct, streams=[(e.circuit,e.parity_mask) for e in stream_exp],
                         polynomials=polys,ledger=ledger,
                         target_terms=[native.z_terms(req.targets[n]) for n in native.NAMES])
    hw=req.base.hardware
    rates={tuple(q):hw.two_qubit_error*(1+.1*sum(q)) for q in hw.edges(width)}
    rows=[]
    for cap in DESIGN['caps']:
        lo,hi=bounds(case,hw,rates,cap)
        status='cut' if hi < -1e-10 else ('direct' if lo > 1e-10 else 'unresolved')
        rows.append(dict(cap=cap,lower=lo,upper=hi,status=status))
    return dict(width=width,seed=seed,results=rows)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--workers',type=int,default=3)
    args=parser.parse_args()
    plan=json.loads(native.DESIGN.read_text())
    manifest=json.loads((native.RESULTS/'validation/suite/manifest.json').read_text())
    template=next(s for s in manifest['provenance']['specifications'] if s['case_id']==plan['template'])
    jobs=[(int(w),seed,template) for w,seeds in plan['seeds'].items() for seed in seeds]
    rows=[]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for i,row in enumerate(pool.map(score,jobs),1):
            rows.append(row)
            if i%8==0: print(i,'of',len(jobs),flush=True)
    (HERE/'native-selector-results.json').write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
