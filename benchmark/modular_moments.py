"""Population MSE of two archived bundles and a joint Z readout, under the local model."""
from __future__ import annotations

import argparse
import json
from functools import lru_cache
from pathlib import Path
import os
import sys
from unittest.mock import patch

os.environ["QISKIT_PARALLEL"] = "FALSE"
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))
import numpy as np
from qiskit import QuantumCircuit
from qiskit.quantum_info import DensityMatrix, Kraus, Operator, Statevector
from qiskit_aer import AerSimulator
from qiskit_aer.noise import depolarizing_error
from wqcc_planner import engine, participant
from wqcc_planner.benchmark import load_suite, write_json
from wqcc_planner.bundle import plan_bundle
from wqcc_planner.instances import HardwareProfile
from wqcc_planner.statistics import product_variance

CASE = "validation-modular-direct-feasible-0"
IDEAL = HardwareProfile()
RESET = Kraus([np.array([[1, 0], [0, 0]]), np.array([[0, 1], [0, 0]])])


@lru_cache(maxsize=None)
def depolarization(rate, n_qubits):
    return depolarizing_error(rate, n_qubits).to_quantumchannel()


def parity_mean(circuit, mask, profile, *, edge_rates=None):
    """Trace of a signed ensemble. The circuits here have no classical control."""
    active = sorted({circuit.find_bit(q).index for ins in circuit.data
                     if ins.operation.name != "barrier" for q in ins.qubits})
    local = {q: i for i, q in enumerate(active)}
    dim = 2 ** len(active)
    state = DensityMatrix.from_int(0, (2,) * len(active))
    written = set()
    for ins in circuit.data:
        op = ins.operation
        if op.name == "barrier":
            continue
        physical = [circuit.find_bit(q).index for q in ins.qubits]
        qubits = [local[q] for q in physical]
        q = physical[0]
        if op.name == "measure":
            bit = circuit.find_bit(ins.clbits[0]).index
            if bit in written:
                raise ValueError("Requires single-write classical bits")
            written.add(bit)
            digit = (np.arange(dim) >> qubits[0]) & 1
            diagonal_blocks = digit[:, None] == digit[None, :]
            data = state.data * diagonal_blocks
            if mask & (1 << bit):
                error = profile.readout_error * (1 + 0.1*q)
                data = data * ((1 - 2*error) * (1 - 2*digit))[:, None]
            state = DensityMatrix(data)
            continue
        if op.name == "reset":
            state = state.evolve(RESET, qargs=qubits)
            continue
        if op.name not in {"rz", "sx", "x", "cx"}:
            raise ValueError(f"Unsupported instruction {op.name}")
        state = state.evolve(Operator(op), qargs=qubits)
        if op.name == "cx":
            error = (profile.two_qubit_error * (1 + 0.1*sum(physical)) if edge_rates is None
                     else edge_rates[tuple(sorted(physical))])
        elif op.name in {"sx", "x"}:
            error = profile.one_qubit_error * (1 + 0.1*q)
        else:
            error = 0.0
        if error:
            state = state.evolve(depolarization(error, len(qubits)), qargs=qubits)
    value = np.trace(state.data)
    assert abs(value.imag) < 1e-11 and abs(value.real) <= 1 + 1e-10
    return float(np.clip(value.real, -1, 1))


def circuit_key(circuit, mask):
    return mask, tuple((ins.operation.name, tuple(ins.operation.params),
                        tuple(circuit.find_bit(q).index for q in ins.qubits),
                        tuple(circuit.find_bit(c).index for c in ins.clbits))
                       for ins in circuit.data)


def target_risk(plan, means, reference, counts):
    mu = plan.constant
    var = 0.0
    for coef, indices in plan.products:
        vals = np.array([means[i] for i in indices])
        condvar = [(1-v*v)/counts[i] for i, v in zip(indices, vals)]
        mu += coef * np.prod(vals)
        var += coef**2 * product_variance(vals, condvar)
    return dict(ideal=float(reference), mean=float(mu), bias=float(mu-reference),
                variance=float(var), mse=float((mu-reference)**2+var), shots=sum(counts))


def official_moments(request, choices, refs, cache):
    def select(target, allocation, limits):
        return engine.plan(target, choices[target.metadata["target_name"]], allocation, limits=limits)
    with patch.object(participant, "build_plan", select):
        bundle = plan_bundle(request, "participant")
    targets = {}
    for name, plan in bundle.target_plans.items():
        records = []
        noiseless = []
        for e in plan.experiments:
            k = circuit_key(e.circuit, e.parity_mask)
            if k not in cache:
                cache[k] = [parity_mean(e.circuit, e.parity_mask, p) for p in (request.base.hardware, IDEAL)]
            mu, mu0 = cache[k]
            records.append(dict(mean=mu, n=e.shots, weight=e.weight))
            noiseless.append(mu0)
        counts = [r["n"] for r in records]
        means = [r["mean"] for r in records]
        assert abs(target_risk(plan, noiseless, refs[name], counts)["bias"]) < 1e-9
        indices = [i for _, ii in plan.products for i in ii]
        assert sorted(indices) == list(range(len(records)))
        targets[name] = dict(risk=target_risk(plan, means, refs[name], counts),
                             products=plan.products, experiments=records, constant=plan.constant)
    return targets


def z_terms(op):
    terms = []
    for label, coeff in op.to_list():
        if set(label)-{"I", "Z"} or abs(coeff.imag)>1e-14:
            raise ValueError("Requires diagonal real Pauli targets")
        terms.append((float(coeff.real), int("".join("1" if p=="Z" else "0" for p in label), 2)))
    return terms


def grouped_readout(request, refs, official):
    base = request.base
    if base.circuit.num_qubits > base.max_width:
        raise ValueError("Full direct execution exceeds the physical width")
    qc = base.circuit.copy()
    qc.measure_all()
    circ, = engine._compile([qc], base)
    terms = [z_terms(obs) for obs in request.targets.values()]
    names = list(request.targets)
    @lru_cache(maxsize=None)
    def moment(mask):
        return parity_mean(circ, mask, base.hardware)
    def cross(a,b):
        return sum(c*d*moment(i^j) for c,i in a for d,j in b)
    means = np.array([sum(c*moment(i) for c,i in t) for t in terms])
    cov = np.array([[cross(a,b) for b in terms] for a in terms])-np.outer(means,means)
    assert np.linalg.eigvalsh(cov).min()>-1e-10
    split_vars=[]
    for n,t in zip(names,terms):
        rec=official[n]
        # The diagonal targets in this instance have no constant and one direct setting per term.
        assert len(t)==len(rec["experiments"])==len(rec["products"])
        assert all(abs(w-p[0])<1e-12 for (w,_),p in zip(t, rec["products"]))
        split_vars.append(sum(c*c*(1-moment(mask)**2)/r["n"]
                              for (c,mask),r in zip(t,rec["experiments"])))
    bias = means - [refs[n] for n in names]
    def summary(variances):
        return {n:dict(ideal=refs[n], mean=means[i], bias=bias[i],
                       variance=variances[i],mse=bias[i]**2+variances[i]) for i,n in enumerate(names)}
    seed_records=[]
    simulator=AerSimulator(method="density_matrix", noise_model=engine._noise_model(base.hardware,base.max_width),
                           max_parallel_threads=1)
    reference_ideal=[sum(c*parity_mean(circ, mask, IDEAL) for c,mask in group) for group in terms]
    assert np.allclose(reference_ideal,[refs[n] for n in names],atol=1e-10)
    for seed in (94701,94702,94703,94704,94705):
        result=simulator.run(circ,shots=base.shots,seed_simulator=seed).result()
        assert result.success
        counts=result.get_counts().int_outcomes()
        assert sum(counts.values())==base.shots
        estimates=[]
        for t in terms:
            estimates.append(sum(n*sum(c*(-1)**((bits&mask).bit_count()%2) for c,mask in t)
                                 for bits,n in counts.items())/base.shots)
        seed_records.append(dict(seed=seed,physical_shots=base.shots, estimates=dict(zip(names,estimates))))
    return dict(targets=names, covariance_one_shot=cov.tolist(), circuit_settings=1, shot_budget=base.shots,
                split_on_common_layout=summary(split_vars), shared=summary(np.diag(cov)/base.shots),
                five_Aer_runs=seed_records, compiled_ops=dict(circ.count_ops()))


def replication_risk(records, counts):
    """R(k) coefficients in 1/k when every setting's base ledger is multiplied by k."""
    mean = records["constant"]
    coefficients = np.zeros(1 + max((len(ids) for _,ids in records["products"]), default=0))
    for weight, ids in records["products"]:
        polynomial = np.array([1.0])
        values = [records["experiments"][i]["mean"] for i in ids]
        mean += weight * np.prod(values)
        for i, mu in zip(ids, values):
            polynomial = np.convolve(polynomial,[mu**2, (1-mu**2)/counts[i]])
        coefficients[1:len(polynomial)] += weight**2 * polynomial[1:]
    coefficients[0] = (mean-records["risk"]["ideal"])**2
    return coefficients


def compare_ledgers(doc, allocation_path):
    counts = json.loads(allocation_path.read_text())
    curves = {}
    for method in ("starter","edge"):
        for rule in ("coefficient","minimax"):
            label=f"{method}/{rule}"
            by_target={}
            for name, records in doc[method].items():
                n = counts[label][name]
                if rule=="coefficient":
                    assert n==[r["n"] for r in records["experiments"]]
                curve=replication_risk(records,n)
                if rule=="coefficient":
                    assert np.isclose(sum(curve),records["risk"]["mse"])
                by_target[name]=curve.tolist()
            curves[label]=by_target
    difference=np.zeros(4)
    for method,sign in (("edge",1),("starter",-1)):
        for curve in curves[method+"/coefficient"].values():
            difference[:len(curve)]+=0.5*sign*np.array(curve)
    # Positive higher-order coefficients and a negative constant give a unique
    # crossing in 1/k for the archived pair, with no parameter fitting.
    assert difference[0]<0 and np.all(difference[1:]>0)
    from scipy.optimize import brentq
    value=lambda k: float(np.polynomial.polynomial.polyval(1/k,difference))
    root=brentq(value,1.0,1e6,xtol=1e-12)
    k=int(np.floor(root))+1
    assert value(k)<0<=value(k-1)
    return dict(mse_polynomials=curves, mean_mse_edge_minus_direct=difference.tolist(),
                crossing_scale=root,first_improving_integer_scale=k,
                first_improving_physical_shots=k*doc["shot_budget"],
                previous_integer_gap=value(k-1),first_improving_integer_gap=value(k))


def official_budget_sweep(doc, stop=72000):
    """Freeze the two circuits, then rerun the actual coefficient allocator at each budget."""
    from wqcc_planner.statistics import allocate_shots
    templates={}
    for method in ("starter","edge"):
        flat=[]
        blocks=[]
        squared_bias=0.
        for records in doc[method].values():
            start=len(flat)
            flat.extend(records["experiments"])
            squared_bias+=records["risk"]["bias"]**2/2
            for arity in sorted({len(ii) for _,ii in records["products"]}):
                sub=[(c,ii) for c,ii in records["products"] if len(ii)==arity]
                index=np.array([ii for _,ii in sub])+start
                weights=np.array([c*c/2 for c,_ in sub])
                blocks.append((weights,index))
        means2=np.square([r["mean"] for r in flat])
        templates[method]=([r["weight"] for r in flat],squared_bias,[
            (w,ix,means2[ix],np.prod(means2[ix],axis=1)) for w,ix in blocks])
    start=max(2*len(t[0]) for t in templates.values())
    def mse(t,b):
        weights,bias,blocks=t
        counts=np.asarray(allocate_shots(weights,b,2))
        variance=sum(float(w@(np.prod(m+(1-m)/counts[ix],axis=1)-base))
                     for w,ix,m,base in blocks)
        return bias+variance
    crossings=[]
    was_lower=None
    checkpoints={}
    for budget in range(start,stop+1):
        direct=mse(templates["starter"],budget)
        cut=mse(templates["edge"],budget)
        lower=cut<direct
        if lower!=was_lower:
            crossings.append(dict(budget=budget,lower="cut" if lower else "direct",mse_difference=cut-direct))
            was_lower=lower
        if budget in (12000,48000,60000,72000):
            checkpoints[str(budget)]=dict(direct=direct,cut=cut)
    return dict(complete_range=[start,stop],transitions=crossings,checkpoints=checkpoints)


def self_check():
    # A deliberately nonterminal measurement and a reset; both recorded signs matter.
    # Use prescribed native gates to prepare an equal superposition.
    qc=QuantumCircuit(1,2)
    qc.sx(0)
    qc.measure(0,0)
    qc.x(0)
    qc.measure(0,1)
    p=HardwareProfile(readout_error=.07)
    assert abs(parity_mean(qc,3,p)+(1-2*.07)**2)<1e-12
    qc=QuantumCircuit(1,1)
    qc.x(0)
    qc.reset(0)
    qc.measure(0,0)
    assert abs(parity_mean(qc,1,p)-(1-2*.07))<1e-12


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",type=Path,default=ROOT/"benchmark/results/modular-moments.json")
    args=ap.parse_args()
    self_check()
    case=next(c for c in load_suite(ROOT/"benchmark/results/validation/suite/manifest.json") if c.case_id==CASE)
    request=case.instance
    state=Statevector.from_instruction(request.base.circuit)
    refs={n:float(state.expectation_value(o).real) for n,o in request.targets.items()}
    archived=json.loads((ROOT/"benchmark/results/validation/cases"/(CASE+".json")).read_text())
    cache={}
    doc={}
    for key in ("starter","edge"):
        choices=archived["plans"][key]["choices"]
        records=official_moments(request,choices,refs,cache)
        assert {n:r["risk"]["shots"] for n,r in records.items()}==archived["plans"][key]["target_shots"]
        doc[key]=records
    doc["grouped"]=grouped_readout(request,refs,doc["starter"])
    doc.update(case_id=CASE,source="Exact signed-density propagation in the frozen synthetic Aer noise model",
               shot_budget=request.base.shots)
    allocations=ROOT/"benchmark/results/allocation-analysis/allocations.json"
    doc["allocation_analysis"]=compare_ledgers(doc,allocations)
    doc["integer_budget_sweep"]=official_budget_sweep(doc)
    args.output.parent.mkdir(exist_ok=True,parents=True)
    write_json(args.output,doc)
    for key in ("starter","edge"):
        print(key,{n:v["risk"] for n,v in doc[key].items()})
    print("replication",doc["allocation_analysis"])


if __name__=="__main__":
    main()
