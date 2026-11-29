"""Feasible cut versus feasible cut when each device holds half the circuit."""
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path
import json
import numpy as np

from bridge_experiment import (BUDGET, DESIGN, HERE, HARDWARE, AerSimulator, Population, QuantumCircuit,
                               build_case, estimate, parity_mean, parity_sign, poly_means, rates_for, risk)
from qiskit_aer.noise import NoiseModel, ReadoutError, depolarizing_error


def compact(circuit, width):
    half=width//2
    active={circuit.find_bit(q).index for ins in circuit.data if ins.operation.name!='barrier' for q in ins.qubits}
    sides={q//half for q in active}
    if len(sides)!=1:
        raise ValueError('Expected a fragment supported on exactly one half')
    side,=sides
    smaller=QuantumCircuit(half,circuit.num_clbits)
    for ins in circuit.data:
        if ins.operation.name=='barrier':
            continue
        smaller.append(ins.operation, [circuit.find_bit(q).index-side*half for q in ins.qubits],
                       [circuit.find_bit(c).index for c in ins.clbits])
    return side,smaller


def compact_backend(width, side, rates):
    half=width//2
    model=NoiseModel()
    for local in range(half):
        q=side*half+local
        p=HARDWARE.one_qubit_error*(1+.1*q)
        e=HARDWARE.readout_error*(1+.1*q)
        model.add_quantum_error(depolarizing_error(p,1),['sx','x'],[local])
        model.add_readout_error(ReadoutError([[1-e,e],[e,1-e]]),[local])
        if local+1<half:
            for a,b in [(q,q+1),(q+1,q)]:
                model.add_quantum_error(depolarizing_error(rates[a,b],2),'cx',[a-side*half,b-side*half])
    return AerSimulator(method='density_matrix',noise_model=model,max_parallel_threads=1)


def native_replay(circuits, obj, n, width, rates, seed):
    devices=[compact_backend(width,side,rates) for side in range(2)]
    plus=[]
    for (side,qc,mask),size,child in zip(circuits,n,np.random.SeedSequence(seed).spawn(len(n)),strict=True):
        measured=devices[side].run(qc,shots=int(size),seed_simulator=int(child.generate_state(1)[0])).result()
        assert measured.success and qc.num_qubits==width//2
        counts=measured.get_counts().int_outcomes()
        assert sum(counts.values())==size
        plus.append(sum(v for b,v in counts.items() if parity_sign(b,mask)==1))
    return dict(seed=seed,physical_shots=int(sum(n)),device_width=width//2,positive=plus,
                estimate=estimate(obj,plus,n).tolist())


def evaluate(width,seed,regime,base):
    case=build_case(width,seed,regime)
    bridge=(width//2-1,width//2)
    def crossing_count(circ):
        return sum(ins.operation.name=='cx' and tuple(sorted(circ.find_bit(q).index for q in ins.qubits))==bridge
                   for ins in circ.data)
    assert crossing_count(case.direct)==1 and all(crossing_count(c)==0 for c,_ in case.streams)
    compacted=[(*compact(c,width),m) for c,m in case.streams]
    groups=len(compacted)
    equal=np.full(groups,BUDGET//groups, dtype=int)
    equal[:BUDGET%groups]+=1
    assert sum(equal)==sum(case.ledger)==BUDGET
    rows=[]
    cache={}
    for profile in DESIGN['profiles']:
        rates=rates_for(width,profile)
        means=[]
        for g,(qc,mask) in enumerate(case.streams):
            keys=tuple(rates[tuple(qc.find_bit(q).index for q in ins.qubits)] for ins in qc.data if ins.operation.name=='cx')
            if (g,keys) not in cache:
                cache[g,keys]=parity_mean(qc,mask,HARDWARE,edge_rates=rates) if mask else 1.
            means.append(cache[g,keys])
        pop=Population(case.polynomials,np.array(means))
        mu=poly_means(case.polynomials,means)
        record=base[profile]
        bias=mu-np.array(record['ideal'])
        def mse(n):
            return float(np.mean(np.diag(pop.covariance(n))+bias**2))
        prior=mse(case.ledger)
        assert abs(prior-record['cut']['mse'])<1e-12
        row=dict(width=width,seed=seed,regime=regime,profile=profile,device_qubits=width//2,
                 supported_classes=groups,prior_mse=prior,equal_mse=mse(equal))
        if seed==DESIGN['seeds'][0] and regime=='polarized' and profile=='bridge_056':
            row['compact_jeffreys_aer']=native_replay(compacted,case.polynomials,case.ledger,width,rates,938189+width)
            row['compact_equal_aer']=native_replay(compacted,case.polynomials,equal,width,rates,938209+width)
        rows.append(row)
    return rows


def main():
    data=json.loads((HERE/'bridge-results.json').read_text())
    base=defaultdict(dict)
    for row in data['rows']:
        base[row['width'],row['seed'],row['regime']][row['profile']]=row
    with ProcessPoolExecutor(max_workers=2) as pool:
        futures=[pool.submit(evaluate,*key,records) for key,records in base.items()]
        rows=[r for f in futures for r in f.result()]
    summary=[]
    for w in DESIGN['widths']:
        s=[r for r in rows if r['width']==w]
        summary.append(dict(width=w,profiles=len(s),wins=sum(r['prior_mse']<r['equal_mse'] for r in s),
                            prior_mse=float(np.mean([r['prior_mse'] for r in s])),
                            equal_mse=float(np.mean([r['equal_mse'] for r in s]))))
    output=dict(scope='Secondary comparison of two feasible cut allocations after enforcing separate modules with inherited channels. Equal ledger differs by at most one shot across classes.',
                summary=summary,rows=rows)
    (HERE/'bridge-forced.json').write_text(json.dumps(output,indent=2)+'\n')
    print(summary)


if __name__=='__main__':
    main()
