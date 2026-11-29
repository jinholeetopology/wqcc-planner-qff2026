"""Physically sample one prespecified feasible native-generator case per width in Aer."""
import json
from pathlib import Path
from copy import deepcopy
from math import fsum
from hashlib import sha256
from native import (HERE, DESIGN, NAMES, RESULTS, case_from_spec, design_cut, layout_summaries,
                    AerSimulator, engine, np, z_terms)
from c2_reuse import estimate


def execute(spec,row,config):
    spec=deepcopy(spec)
    width,seed=row['width'],row['seed']
    spec['kwargs'].update(seed=seed,n_qubits=width,max_width=width,module_size=width//2)
    req=case_from_spec(spec,shots=config['budget']).instance
    native=AerSimulator(method='density_matrix',noise_model=engine._noise_model(req.base.hardware,width),
                        max_parallel_threads=1)
    _, pairs, _=layout_summaries(req)
    streams,terms,ledger,_=design_cut(req,pairs)
    assert row['matched']['ledger']==ledger.tolist()
    cut_counts=[]
    class_seeds=np.random.SeedSequence(config['cut_seed']+width).spawn(len(streams))
    for e,n,s in zip(streams,ledger,class_seeds,strict=True):
        res=native.run(e.circuit,shots=int(n),seed_simulator=int(s.generate_state(1)[0])).result()
        assert res.success
        counts=res.get_counts().int_outcomes()
        assert sum(counts.values())==n
        cut_counts.append(sum(k for bits,k in counts.items() if (bits&e.parity_mask).bit_count()%2==0))
    direct=req.base.circuit.copy()
    direct.measure_all()
    compiled,=engine._compile([direct],req.base)
    res=native.run(compiled,shots=config['budget'],seed_simulator=config['direct_seed']+width).result()
    assert res.success
    raw=res.get_counts().int_outcomes()
    assert sum(raw.values())==config['budget']==int(sum(ledger))
    def read(obs):
        masks=z_terms(obs)
        return fsum(n*c*(-1)**((bits&mask).bit_count()%2)
                    for bits,n in raw.items() for c,mask in masks)/config['budget']
    return dict(width=width,circuit_seed=seed,
                cut=dict(shots=int(sum(ledger)),classes=len(ledger),ledger=ledger.tolist(),
                         positive_signs=cut_counts,estimates=estimate(terms,cut_counts,ledger).tolist()),
                direct=dict(shots=sum(raw.values()),counts=raw,estimates=[read(req.targets[n]) for n in NAMES]))


if __name__=='__main__':
    design=HERE/'native-execution-design.json'
    config=json.loads(design.read_text())
    outcome=json.loads((HERE/'native-results.json').read_text())
    specs=json.loads((RESULTS/'validation/suite/manifest.json').read_text())['provenance']['specifications']
    spec=next(s for s in specs if s['case_id']==json.loads(DESIGN.read_text())['template'])
    rows=[]
    for width in (6,8):
        applicable=[r for r in outcome['cases'] if r['width']==width and r['cohort']=='fresh' and r['matched']['feasible']]
        rows.append(execute(spec,min(applicable,key=lambda r:r['seed']),config))
    result=dict(design_sha256=sha256(design.read_bytes()).hexdigest(),cases=rows)
    (HERE/'native-execution.json').write_text(json.dumps(result,indent=2)+'\n')
    print([(r['width'],r['circuit_seed'],r['cut']['estimates'],r['direct']['estimates']) for r in rows])
