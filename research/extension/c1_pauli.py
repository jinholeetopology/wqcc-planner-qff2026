"""Observable-specific model bias intervals for WQCC parity-product plans.

Run with the project interpreter. Selection contracts only the channel difference
on the known preparation. The evaluator is independent and runs after selection.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import product
import json
from math import cos, sin, prod, fsum, sqrt
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / 'benchmark'))
from followup import (case_from_spec, fresh_profiles, pool_for, choose, assemble, specs, STRATEGIES,
                      LIMITS, SHOTS, allocate_shots)
from modular_moments import circuit_key, parity_mean, target_risk
import numpy as np

CAPS = (8, 32, 256)
DESIGN = {"caps": CAPS, "shots": SHOTS, "holdout_seeds": [817301+i for i in range(8)],
          "policy": "minimize mean target upper bound on squared bias plus disjoint-product variance envelope",
          "cases": "two four-qubit instances in each of four WQCC families per cohort, each with left and center hotspot",
          "ablation": "polygon constraints use only signed parity-mean change; do not supply either marginal mean"}


@lru_cache(maxsize=None)
def clifford_table(gate):
    from qiskit.circuit.library import CXGate, SXGate, XGate
    from qiskit.quantum_info import Operator
    unitary = Operator({"cx": CXGate, "x": XGate, "sx": SXGate}[gate]()).data
    matrices = [np.eye(2), np.array([[0,1],[1,0]]), np.array([[0,-1j],[1j,0]]), np.diag([1,-1])]
    k = 2 if gate == 'cx' else 1
    basis = {}
    for digits in product(range(4), repeat=k):
        matrix = np.eye(1)
        for i in reversed(digits):
            matrix = np.kron(matrix,matrices[i])
        basis[digits] = matrix
    table = {}
    for digits,p in basis.items():
        moved = unitary.conj().T @ p @ unitary
        cs = {key:int(round((q.conj().T @ moved).trace().real / 2**k)) for key,q in basis.items()}
        (label,sign), = [(key,val) for key,val in cs.items() if val]
        table[digits] = [(label,sign)]
    return table


def local_step(name, digits, params, retained):
    if name in ('sx','x','cx'):
        return clifford_table(name)[digits]
    d, = digits
    if name == 'rz':
        if d in (0,3):
            return [(digits,1.)]
        theta, = params
        return [((d,),cos(theta)),((3-d,),-sin(theta) if d==1 else sin(theta))]
    if name == 'measure':
        if d in (1,2):
            return []
        return [((3-d if retained else d,),1.)]
    if name == 'reset':
        return [((0,),1.)] if d in (0,3) else []
    raise ValueError(name)


def compress(coefficients, cap):
    entries=[(label,coeff) for label,coeff in coefficients.items() if coeff]
    if len(entries)<=cap:
        return dict(entries),0.
    entries.sort(key=lambda item: (-abs(item[1]),item[0]))
    return dict(entries[:cap]),fsum(abs(x[1]) for x in entries[cap:])


def bias_interval(circuit, mask, hw, edge_rates, cap):
    ideal={(0,)*circuit.num_qubits:1.0}
    defect={}
    ideal_tail=defect_tail=0.
    written=set()
    for ins in reversed(circuit.data):
        name=ins.operation.name
        if name=='barrier':
            continue
        qs=tuple(circuit.find_bit(q).index for q in ins.qubits)
        params=tuple(ins.operation.params)
        retained=False
        if name=='measure':
            bit=circuit.find_bit(ins.clbits[0]).index
            if bit in written:
                raise ValueError('Only single-write measurement bits are supported')
            written.add(bit)
            retained=bool(mask & (1<<bit))
        if name=='cx':
            rate=edge_rates[tuple(sorted(qs))]
        elif name in ('sx','x'):
            rate=hw.one_qubit_error*(1+0.1*qs[0])
        elif name=='measure' and retained:
            rate=hw.readout_error*(1+0.1*qs[0])
        else:
            rate=0.
        ideal_next=defaultdict(float)
        defect_next=defaultdict(float)
        for label in ideal.keys() | defect.keys():
            digits=tuple(label[q] for q in qs)
            if name=='measure' and retained:
                attenuation=1-2*rate
            elif name in ('cx','sx','x') and any(digits):
                attenuation=1-rate
            else:
                attenuation=1.
            hc=ideal.get(label,0.)
            dc=attenuation*defect.get(label,0.)+(attenuation-1)*hc
            for next_digits,coeff in local_step(name,digits,params,retained):
                new=list(label)
                for q,d in zip(qs,next_digits):
                    new[q]=d
                key=tuple(new)
                ideal_next[key]+=coeff*hc
                defect_next[key]+=coeff*dc
        ideal, h_loss=compress(ideal_next,cap)
        defect, d_loss=compress(defect_next,cap)
        defect_tail+=2*rate*ideal_tail+d_loss
        ideal_tail+=h_loss
    value=fsum(c for label,c in defect.items() if all(d in (0,3) for d in label))
    return max(-2.,value-defect_tail), min(2.,value+defect_tail)


@lru_cache(maxsize=20000)
def polygon(lo,hi):
    points=set()
    for x in (-1.,1.):
        for y in (-1.,1.):
            if lo<=y-x<=hi:
                points.add((x,y))
        for d in (lo,hi):
            if -1<=x+d<=1: points.add((x,x+d))
            if -1<=x-d<=1: points.add((x-d,x))
    if not points:
        raise ValueError((lo,hi))
    return tuple(points)


def product_interval(ds):
    if len(ds)==1: return ds[0]
    vals=[prod(p[1] for p in ps)-prod(p[0] for p in ps)
          for ps in product(*(polygon(*d) for d in ds))]
    return min(vals),max(vals)


def score_target(plan, shifts):
    lower=upper=0.
    for coefficient, indices in plan.products:
        l,u=product_interval([shifts[i] for i in indices])
        lower+=min(coefficient*l,coefficient*u)
        upper+=max(coefficient*l,coefficient*u)
    return lower,upper


def unique_settings(pools):
    """Index the physical channels used by every compiled target candidate."""
    raw={}
    for pool in pools:
        for c in pool:
            for e in c['plan'].experiments:
                key=circuit_key(e.circuit,e.parity_mask)
                raw.setdefault(key,e)
    return raw


def rank_compiled(pools, raw, combinations, hardware, rates, cap):
    """Freeze a choice using only compiled data and the proposed model."""
    rows = {}
    shifts={k:bias_interval(e.circuit,e.parity_mask,hardware,rates,cap)
            for k,e in raw.items()}
    target_bounds={}
    for i,pool in enumerate(pools):
        for c in pool:
            plan=c['plan']
            target_bounds[i,plan.strategy]=score_target(plan,[shifts[circuit_key(e.circuit,e.parity_mask)]
                                                                for e in plan.experiments])
    for combo in combinations:
        pair=tuple(combo['choices'])
        bounds=[target_bounds[i,s] for i,s in enumerate(pair)]
        lower=fsum((max(0.,l,-u))**2 for l,u in bounds)/len(pair)
        upper=fsum(max(abs(l),abs(u))**2+p['envelope'] for (l,u),p in zip(bounds,combo['parts']))/len(pair)
        rows['|'.join(pair)]=dict(lower=lower,upper=upper,bias=bounds)
    def order(c):
        pair=tuple(c['choices'])
        return (rows['|'.join(pair)]['upper'], sum(s!='direct' for s in pair),
                sum(p['settings'] for p in c['parts']), tuple(STRATEGIES.index(s) for s in pair))
    winner=tuple(min(combinations,key=order)['choices'])
    return winner, rows, shifts


def plan_with_bias_certificate(request, rates, cap=32):
    """Return a normal BundlePlan for the two-target, 12,000-shot research design.

    The caller supplies a map of rates in both edge directions and configures
    that same map on the execution backend. No evaluator enters this function.
    """
    if request.base.shots != SHOTS or len(request.targets) != 2 or cap < 1:
        raise ValueError('This adapter supports two nonconstant targets, 12,000 shots and positive caps.')
    pools = pool_for(request)
    _, combinations = choose(request, pools, rates)
    winner, rows, _ = rank_compiled(pools, unique_settings(pools), combinations,
                                    request.base.hardware, rates, cap)
    bundle = assemble(request, pools, winner)
    return bundle, rows['|'.join(winner)]


def test_case(spec, cohort):
    request=case_from_spec(spec,shots=SHOTS).instance
    pools=pool_for(request)
    candidates=[{c['plan'].strategy:c['plan'] for c in pool} for pool in pools]
    names=list(request.targets)
    result={}
    for profile,rates in fresh_profiles(request.base.hardware).items():
        baseline, combinations=choose(request,pools,rates)
        raw = unique_settings(pools)
        shifts_by_cap, chosen, rows = {}, {}, {}
        for cap in CAPS:
            winner, scores, shifts = rank_compiled(pools, raw, combinations, request.base.hardware, rates, cap)
            shifts_by_cap[cap] = shifts
            chosen[str(cap)] = '|'.join(winner)
            for pair, score in scores.items():
                rows.setdefault(pair, {})[cap] = score
        # Evaluation starts only after all cap-based decisions on this profile.
        from modular_moments import IDEAL
        from qiskit.quantum_info import Statevector
        state=Statevector.from_instruction(request.base.circuit)
        ideal={n:float(state.expectation_value(o).real) for n,o in request.targets.items()}
        exact={k:parity_mean(e.circuit,e.parity_mask,request.base.hardware,edge_rates=rates)
               for k,e in raw.items()}
        original={k:parity_mean(e.circuit,e.parity_mask,IDEAL) for k,e in raw.items()}
        max_errors={}
        for cap, shifts in shifts_by_cap.items():
            violation=max(max(0.,lo-(exact[k]-original[k]),(exact[k]-original[k])-hi)
                          for k,(lo,hi) in shifts.items())
            assert violation<5e-10, (cohort,spec['case_id'],cap,violation)
            max_errors[cap]=violation
        for combo in combinations:
            pair=tuple(combo['choices'])
            plans=[p[s] for p,s in zip(candidates,pair)]
            led=allocate_shots([e.weight for p in plans for e in p.experiments],SHOTS,LIMITS.min_shots_per_experiment)
            offset=0
            exact_targets=[]
            for n,p in zip(names,plans):
                means=[exact[circuit_key(e.circuit,e.parity_mask)] for e in p.experiments]
                counts=led[offset:offset+len(means)]; offset+=len(means)
                exact_targets.append(target_risk(p,means,ideal[n],counts))
            loss=fsum(t['mse'] for t in exact_targets)/len(names)
            row=rows['|'.join(pair)]
            row['actual']=loss
            for cap in CAPS:
                low,high=row[cap]['lower'],row[cap]['upper']
                assert low-5e-10 <= loss <= high+5e-10
                for t,(l,u) in zip(exact_targets,row[cap]['bias']):
                    assert l-5e-10<=t['bias']<=u+5e-10
        chosen.update(edge='|'.join(baseline['joint_envelope_edge']),starter='|'.join(baseline['starter']))
        chosen['oracle']=min(rows,key=lambda p:rows[p]['actual'])
        result[profile]=dict(choices=chosen,unique_settings=len(raw),loss={m:rows[p]['actual'] for m,p in chosen.items()},
                             max_fragment_violation=max_errors,pairs=rows)
    return result


def main():
    design_file=HERE/'c1_design.json'
    design_text=json.dumps(DESIGN,indent=2)
    if design_file.exists() and design_file.read_text()!=design_text:
        raise RuntimeError('Design changed')
    design_file.write_text(design_text)
    cases={}
    for cohort in ('archive','holdout'):
        blocks=[]
        for i,s in enumerate(specs()):
            if cohort=='holdout':
                s['kwargs']['seed']=DESIGN['holdout_seeds'][i]
            cid=cohort+'-'+s['case_id']
            print(cid,flush=True)
            cases[cid]=test_case(s,cohort)
            blocks.extend(cases[cid].values())
        methods=list(blocks[0]['choices'])
        print({m:sqrt(fsum(b['loss'][m] for b in blocks)/len(blocks)) for m in methods},flush=True)
        (HERE/'c1_results.json').write_text(json.dumps({'design':DESIGN,'cases':cases},indent=2))

if __name__=='__main__':
    main()
