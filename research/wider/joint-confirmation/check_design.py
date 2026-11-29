"""Check that the new logical programs are distinct from every archived native seed."""
from copy import deepcopy
from hashlib import sha256
from math import comb, fsum
import json

from evaluate import HERE, WIDE, LOCK, digest, dump, load_design, native
from paid_rule import get_template


def fingerprint(template,w,seed):
    spec=deepcopy(template)
    spec['kwargs'].update(seed=seed,n_qubits=w,max_width=w,module_size=w//2)
    circuit=native.case_from_spec(spec,shots=12000).instance.base.circuit
    gates=[(inst.operation.name,[circuit.find_bit(q).index for q in inst.qubits],
            [float(x).hex() for x in inst.operation.params]) for inst in circuit.data]
    return sha256(json.dumps((w,gates),separators=(',',':')).encode()).hexdigest()


def main():
    d=load_design()
    old=set()
    for file in ('pilot/holdout.json','native-results.json','native-confirmation.json'):
        old.update((r['width'],r['seed']) for r in json.loads((WIDE/file).read_text())['cases'])
    template=get_template()
    archived={fingerprint(template,w,s) for w,s in old}
    new=[fingerprint(template,int(w),s) for w,seeds in d['seeds'].items() for s in seeds]
    assert len(set(new))==len(new)==1280 and not set(new).intersection(archived)
    # Independently enumerate the positive-count outcomes on training circuits.
    separate=json.loads((WIDE/'pilot/holdout.json').read_text())['cases']
    joint=json.loads((WIDE/'pilot/grouped-holdout.json').read_text())['cases']
    n=sum(r['width']==6 for r in separate)
    baseline=0.
    increments=[0.]*179
    for r,g in zip(separate,joint,strict=True):
        if r['width']!=6 or r['route']!='query':
            continue
        p=(1+r['direct_mean'][0])/2
        baseline+=g['group_cut_main']-g['group_graph']
        for j in range(179):
            increments[j]+=comb(256,j)*p**j*(1-p)**(256-j)*(r['direct_main']-g['group_cut_main'])
    grid={k:(baseline+fsum(increments[:k+1]))/n for k in range(-1,179)}
    residual=max(abs(gap-d['training_grid_mean_paid_minus_joint'][str(k)]) for k,gap in grid.items())
    assert min(grid,key=grid.get)==d['cutoff']==162 and residual<1e-12
    output=dict(design_sha256=digest(LOCK),previous_native_seed_pairs=len(old),
                distinct_old_gate_lists=len(archived),distinct_new_gate_lists=len(set(new)),old_new_intersection=0,
                new_gate_list_collection_sha256=sha256(''.join(sorted(new)).encode()).hexdigest(),
                independent_training_grid_discrepancy=residual)
    dump(HERE/'design-check.json',output)
    print(output)


if __name__=='__main__':
    main()
