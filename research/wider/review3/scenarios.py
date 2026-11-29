"""Frozen-layout synthetic channel sensitivity and a disordered spin transfer test."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
from dataclasses import replace
from functools import lru_cache
from hashlib import sha256
from math import fsum, prod
from pathlib import Path
import json
import sys
import numpy as np
from scipy.stats import binom

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'joint-confirmation'))
from evaluate import native, mag_indices, trimmed, Population
from paid_rule import get_template
from qiskit.quantum_info import SparsePauliOp
from wqcc_planner.instances import pauli_label

B=12000
# These are deliberate perturbations of the workbook model, not measured calibrations.
BLOCKS={'reference':(1.,0.),'context_only':(1.,.04),'lower_noise':(.65,.015),'higher_noise':(1.45,.06)}


def save(p,obj):
    p.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n')


def freeze():
    old=json.loads((HERE.parent/'joint-confirmation/design.json').read_text())
    design=dict(measured_hardware=False,budget=B,blocks=BLOCKS,
                modular={w:s[:12] for w,s in old['seeds'].items()},
                spin={str(w):list(range(30281100+w*100,30281100+w*100+24)) for w in (6,8)},
                estimators='Original full shared direct D, original separate S, inherited no-pilot graph J, endpoint blend .08 at six and zero at eight, 256/162 fixed pilot at six. Spin sets the two targets to the relabeled path endpoint ZZ and mean Z on the official one-step spin generator. Equal target weights.',
                context='For the full simultaneous all-Z circuit only, after independent readout apply x_i <- x_i XOR x_(i+1) on all physical ring sites with the stated event probability, using original bits simultaneously. All physical error probabilities are multiplied by the gate/readout scale. Freeze gates, layouts and ledgers across scenarios.')
    path=HERE/'scenario-design.json'
    if path.exists(): assert json.loads(path.read_text())==json.loads(json.dumps(design))
    save(path,design)
    return design


def adjoint_moment(circuit,raw,width,gamma):
    # Bijection between full-width classical destinations and physical readout sites.
    physical={circuit.find_bit(i.qubits[0]).index:circuit.find_bit(i.clbits[0]).index
              for i in circuit.data if i.operation.name=='measure'}
    assert set(physical)==set(range(width)) and set(physical.values())==set(range(width))
    @lru_cache(None)
    def moment(mask):
        coupled=mask
        for i,bit in physical.items():
            if mask & (1<<bit):
                coupled^=1<<physical[(i+1)%width]
        return (1-gamma)*raw(mask)+gamma*raw(coupled)
    return moment


def circuit_case(job):
    family,w,seed=job
    spec=deepcopy(get_template())
    spec['kwargs'].update(family=family,n_qubits=w,max_width=w,module_size=w//2,seed=seed)
    if family=='spin': spec['kwargs']['graph']='path'
    req=native.case_from_spec(spec,shots=B).instance
    if family=='spin':
        perm=req.base.metadata['logical_to_circuit']
        obs=SparsePauliOp.from_list([(pauli_label(w,{perm[0]:'Z',perm[-1]:'Z'}),1.)])
        req=replace(req,targets={**req.targets,'primary':obs})
    circ=req.base.circuit.copy()
    circ.measure_all()
    compiled,=native.engine._compile([circ],req.base)
    _,pairs,edges=native.layout_summaries(req)
    try:
        streams,polys,ledger,_=native.design_cut(req,pairs)
    except native.engine.InfeasiblePlan:
        streams=None
    target=[native.z_terms(req.targets[n]) for n in native.NAMES]
    state=native.Statevector.from_instruction(req.base.circuit)
    ideal=np.array([state.expectation_value(req.targets[n]).real for n in native.NAMES])
    pilot=256 if streams and w==6 and compiled.count_ops().get('cx',0)<=7 else 0
    if streams:
        idx=mag_indices(polys,w)
        floor=max(2,max(max(Counter(word).values(),default=0) for terms in polys for _,word in terms))
        main=trimmed(ledger,floor,pilot)
        assert all(len({e.circuit.find_bit(ins.qubits[0]).index for ins in e.circuit.data if ins.operation.name=='measure'})<w for e in streams)
    blocks={}
    for name,(scale,gamma) in BLOCKS.items():
        hw=req.base.hardware
        model=replace(hw,one_qubit_error=hw.one_qubit_error*scale,two_qubit_error=hw.two_qubit_error*scale,readout_error=hw.readout_error*scale)
        ev=native.Evaluator(model,w)
        mom=adjoint_moment(compiled,lru_cache(None)(ev.terminal(compiled)),w,gamma)
        mean=np.array([sum(c*mom(mask) for c,mask in t) for t in target])
        second=np.array([fsum(c*d*mom(i^j) for c,i in t for d,j in t) for t in target])
        variance=second-mean**2
        direct=float(np.mean((mean-ideal)**2+variance/B))
        r=dict(direct=direct,direct_mean=mean.tolist(),local_abs_Z=float(np.mean([abs(mom(mask)) for _,mask in target[1]])))
        if streams:
            mu=np.array([ev.expectation(e) for e in streams])
            cm=np.array([sum(c*prod(mu[i] for i in word) for c,word in t) for t in polys])
            pop=Population(polys,mu)
            var=np.diag(pop.covariance(ledger))
            mvar=np.diag(pop.covariance(main)) if pilot else var
            def joint(v,counts,weight):
                n=sum(counts[idx])
                z=(1-weight)*cm[0]+weight*mean[0]
                vz=(1-weight)**2*v[0]+weight**2*variance[0]/n
                return float(((z-ideal[0])**2+vz+(mean[1]-ideal[1])**2+variance[1]/n)/2)
            j=joint(var,ledger,0.)
            r.update(separate=float(np.mean((cm-ideal)**2+var)),joint=j,
                     mix=joint(var,ledger,.08 if w==6 else 0.))
            if w==6:
                q=float(binom.cdf(162,256,(1+mean[0])/2)) if pilot else 0.
                dm=direct+float(np.mean(variance))*(1/(B-pilot)-1/B)
                r['paid']=q*dm+(1-q)*joint(mvar,main,0.)
        else:
            r.update(separate=direct,joint=direct,mix=direct)
            if w==6:r['paid']=direct
        blocks[name]=r
    return dict(family=family,width=w,seed=seed,feasible=streams is not None,ideal=ideal.tolist(),
                layout_digest=sha256(str(native.circuit_key(compiled,0)).encode()).hexdigest(),blocks=blocks)


if __name__=='__main__':
    d=freeze()
    jobs=[(family,int(w),s) for family in ('modular','spin') for w,seeds in d[family].items() for s in seeds]
    with ProcessPoolExecutor(max_workers=2) as pool:
        rows=[]
        for i,r in enumerate(pool.map(circuit_case,jobs),1):
            rows.append(r)
            if i%8==0:print(i,len(jobs),flush=True)
    archived={r['seed']:r for r in json.loads((HERE.parent/'joint-confirmation/holdout.json').read_text())['cases']}
    err=max(abs(r['blocks']['reference'][k]-archived[r['seed']][k]) for r in rows if r['family']=='modular' for k in ('direct','separate','joint'))
    assert err<1e-11
    result={}
    for fam in ('modular','spin'):
        for w in (6,8):
            cohort=[r for r in rows if r['family']==fam and r['width']==w]
            result[f'{fam}-{w}']={name:{k:float(np.mean([r['blocks'][name][k] for r in cohort])) for k in ('direct','separate','joint','mix','local_abs_Z')+(('paid',) if w==6 else ())} for name in BLOCKS}
    save(HERE/'scenarios.json',dict(reference_discrepancy=err,summary=result,rows=rows))
    print(result,flush=True)
