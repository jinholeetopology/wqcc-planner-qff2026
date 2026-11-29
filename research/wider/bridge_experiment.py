"""Controlled one-bridge comparison with two observables and one physical shot budget."""
from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache
from hashlib import sha256
from itertools import product
from pathlib import Path
import argparse
import json
import math
import os
import sys

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[variable] = "1"
os.environ["QISKIT_PARALLEL"] = "FALSE"

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "research/extension"))
sys.path.insert(0, str(ROOT / "python"))
from c2_reuse import LedgerObjective, Population, estimate
from modular_moments import IDEAL, circuit_key, parity_mean
from followup import noise_model
from qiskit import QuantumCircuit, transpile
from qiskit.quantum_info import PauliList, Statevector
from qiskit.transpiler import CouplingMap
from qiskit_addon_cutting import generate_cutting_experiments, partition_problem
from qiskit_addon_cutting.utils.observable_grouping import ObservableCollection
from qiskit_aer import AerSimulator
from wqcc_planner.instances import HardwareProfile
import numpy as np

DESIGN_FILE = HERE / "bridge-design.json"
DESIGN = json.loads(DESIGN_FILE.read_text())
HARDWARE = HardwareProfile(name="pinned-bridge",topology="line",one_qubit_error=.0005,readout_error=.005)
BUDGET = 12000


@dataclass
class BridgeCase:
    logical: QuantumCircuit
    direct: QuantumCircuit
    target_terms: list
    streams: list
    polynomials: list
    ledger: np.ndarray
    design_certificate: dict
    rows: int
    qpd_recipes: int


def circuit_family(width, seed, regime):
    count = width // 2
    rng = np.random.default_rng(seed + 1000*width)
    a, b = DESIGN["regimes"][regime]
    angles = rng.uniform(a,b,width)
    analyzers = rng.uniform(-.12,.12,width)
    circuit = QuantumCircuit(width)
    for q, angle in enumerate(angles):
        circuit.ry(angle, q)
    for q in range(count-1):
        circuit.cx(q,q+1)
    for q in range(width-1,count,-1):
        circuit.cx(q,q-1)
    circuit.cx(count-1,count)
    for q in range(count,width-1):
        circuit.cx(q,q+1)
    for q, angle in enumerate(analyzers):
        circuit.ry(angle,q)
    return circuit


def rates_for(width, profile):
    if profile not in DESIGN["profiles"]:
        raise ValueError(f"Unknown profile {profile}")
    hot = width//2-1 if profile.startswith("bridge") else 0
    peak = {"uniform_low":.003, "056":.056, "120":.120}[profile.split("_")[1] if profile!="uniform_low" else profile]
    return {(a,b):(peak if min(a,b)==hot else .003) for a,b in HARDWARE.edges(width)}


def compile_at(circuits, layout, width, seed):
    compiled = transpile(circuits, basis_gates=["rz","sx","x","cx","reset"],
                         coupling_map=CouplingMap(HARDWARE.edges(width)),
                         initial_layout=layout, optimization_level=1, seed_transpiler=seed,
                         num_processes=1)
    for circuit in compiled:
        assert circuit.layout.final_index_layout(filter_ancillas=True) == layout
        used={circuit.find_bit(q).index for ins in circuit.data if ins.operation.name!="barrier" for q in ins.qubits}
        assert used.issubset(layout)
    return compiled


def parity_for(subcircuit, mask):
    total=0
    for register in subcircuit.cregs:
        for pos, bit in enumerate(register):
            if register.name == "qpd_measurements" or (register.name=="observable_measurements" and mask & (1<<pos)):
                total |= 1<<subcircuit.find_bit(bit).index
    return total


def build_case(width, seed, regime):
    logical=circuit_family(width,seed,regime)
    layout=list(range(width))
    direct_measured=logical.copy()
    direct_measured.measure_all()
    direct,=compile_at([direct_measured],layout,width,seed)
    assert all(direct.find_bit(ins.clbits[0]).index == direct.find_bit(ins.qubits[0]).index
               for ins in direct.data if ins.operation.name == "measure")
    middle=width//2
    labels=[0]*middle+[1]*middle
    target_terms=[[(1.,1+(1<<(width-1)))],[(1/width,1<<i) for i in range(width)]]
    streams=[]
    registry={}
    polynomials=[]
    rows=0
    for target in target_terms:
        polynomial=[]
        for weight, mask in target:
            label=''.join('Z' if mask & (1<<q) else 'I' for q in reversed(layout))
            problem=partition_problem(logical,partition_labels=labels,observables=PauliList([label]))
            assert len(problem.bases)==1
            circuits,coefficients=generate_cutting_experiments(problem.subcircuits,problem.subobservables,num_samples=np.inf)
            assert len(coefficients)==6
            mapping=[]
            for group, native in circuits.items():
                mask_group=ObservableCollection(problem.subobservables[group]).groups[0].pauli_bitmasks[0]
                selected=layout[:middle] if group==0 else layout[middle:]
                indices=[]
                for original, inside in zip(native,compile_at(native,selected,width,seed),strict=True):
                    mask_in=parity_for(original,mask_group)
                    key=circuit_key(inside,mask_in)
                    if key not in registry:
                        registry[key]=len(streams)
                        streams.append((inside,mask_in))
                    indices.append(registry[key])
                mapping.append(indices)
                rows+=len(native)
            for i,(coef,_) in enumerate(coefficients):
                polynomial.append((weight*coef,tuple(part[i] for part in mapping)))
        polynomials.append(polynomial)
    assert rows == 12*(width+1)
    objective=LedgerObjective.symmetric_prior(polynomials,len(streams))
    ledger, cert=objective.solve(BUDGET,floor=2)
    assert sum(ledger)==BUDGET and min(ledger)>=2
    return BridgeCase(logical,direct,target_terms,streams,polynomials,ledger,cert,rows,6)


def parity_sign(bits, mask):
    return 1-2*((int(bits)&mask).bit_count()%2)


def observations(terms, width):
    return np.array([[sum(c*parity_sign(bits,mask) for c,mask in group)
                      for group in terms] for bits in range(1<<width)])


def simulate_distribution(direct, width, edge_rates):
    unitary=direct.remove_final_measurements(inplace=False)
    unitary.save_probabilities()
    backend=AerSimulator(method="density_matrix",noise_model=noise_model(edge_rates)(HARDWARE,width),
                         max_parallel_threads=1)
    job=backend.run(unitary,shots=1).result()
    assert job.success
    p=np.asarray(job.data(0)["probabilities"]).copy()
    for q in range(width):
        rate=HARDWARE.readout_error*(1+.1*q)
        p=(1-rate)*p+rate*p[np.arange(len(p))^(1<<q)]
    assert abs(sum(p)-1)<1e-10
    return p


def poly_means(terms, mus):
    return np.array([math.fsum(c*math.prod(mus[i] for i in word) for c,word in group) for group in terms])


def risk(mu, cov, ideal):
    variances=np.diag(cov)
    bias=mu-ideal
    return dict(mean=mu.tolist(),bias=bias.tolist(),variance=variances.tolist(),
                covariance=cov.tolist(),target_mse=(bias**2+variances).tolist(),
                mse=float(np.mean(bias**2+variances)))


def raw_execution(case, width, edge_rates, shot_seed):
    backend=AerSimulator(method="density_matrix",noise_model=noise_model(edge_rates)(HARDWARE,width),
                         max_parallel_threads=1)
    seed_sequence=np.random.SeedSequence(shot_seed).spawn(len(case.streams)+1)
    def counts(circuit, shots, seed):
        out=backend.run(circuit,shots=int(shots),seed_simulator=int(seed.generate_state(1)[0])).result()
        assert out.success
        records=out.get_counts().int_outcomes()
        assert sum(records.values())==shots
        return records
    direct_counts=counts(case.direct,BUDGET,seed_sequence[0])
    values=observations(case.target_terms,width)
    direct=np.sum([val*values[bit] for bit,val in direct_counts.items()],axis=0)/BUDGET
    positives=[]
    for (circuit,mask),n,seed in zip(case.streams,case.ledger,seed_sequence[1:],strict=True):
        rec=counts(circuit,n,seed)
        positives.append(sum(val for bit,val in rec.items() if parity_sign(bit,mask)==1))
    return dict(seed=shot_seed,direct_counts=direct_counts,direct=direct.tolist(),cut_positive=positives,
                ledger=case.ledger.tolist(),cut=estimate(case.polynomials,positives,case.ledger).tolist(),
                direct_shots=BUDGET,cut_shots=int(sum(case.ledger)))


def run_seed(width, seed, regime, raw_check):
    case=build_case(width,seed,regime)
    values=observations(case.target_terms,width)
    ideal=Statevector.from_instruction(case.logical).probabilities() @ values
    ideal_mus=[parity_mean(c,m,IDEAL) if m else 1. for c,m in case.streams]
    ideal_gap=float(max(abs(poly_means(case.polynomials,ideal_mus)-ideal)))
    assert ideal_gap<1e-9
    cache={}
    rows=[]
    for profile in DESIGN["profiles"]:
        rates=rates_for(width,profile)
        probs=simulate_distribution(case.direct,width,rates)
        mu=probs @ values
        cov=((values.T*probs) @ values - np.outer(mu,mu))/BUDGET
        direct=risk(mu,cov,ideal)
        mus=[]
        for i,(circuit,mask) in enumerate(case.streams):
            local_rates=tuple(rates[tuple(circuit.find_bit(q).index for q in ins.qubits)]
                              for ins in circuit.data if ins.operation.name == "cx")
            key=(i,local_rates)
            if key not in cache:
                cache[key]=parity_mean(circuit,mask,HARDWARE,edge_rates=rates) if mask else 1.
            mus.append(cache[key])
        mus=np.array(mus)
        cut=risk(poly_means(case.polynomials,mus),Population(case.polynomials,mus).covariance(case.ledger),ideal)
        rec=dict(width=width,seed=seed,regime=regime,profile=profile,ideal=ideal.tolist(),direct=direct,cut=cut,
                 gap=cut['mse']-direct['mse'])
        if raw_check and seed==DESIGN['seeds'][0] and regime=="polarized" and profile=="bridge_056":
            rec["raw_aer"]=raw_execution(case,width,rates,621910+width)
            # Independent signed-density cross-check of noisy direct readout (endpoint parity).
            endpoint=parity_mean(case.direct,case.target_terms[0][0][1],HARDWARE,edge_rates=rates)
            rec["direct_density_crosscheck"]=abs(endpoint-mu[0])
            assert rec["direct_density_crosscheck"]<1e-10
        rows.append(rec)
    return dict(width=width,seed=seed,regime=regime,classes=len(case.streams),ledger=case.ledger.tolist(),
                qpd_recipes=case.qpd_recipes,recipe_rows=case.rows,noiseless_max_error=ideal_gap,
                allocation_certificate=case.design_certificate,rows=rows)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=2)
    args=parser.parse_args()
    from concurrent.futures import ProcessPoolExecutor
    jobs=list(product(DESIGN["widths"],DESIGN["seeds"],DESIGN["regimes"]))
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures=[pool.submit(run_seed,*job,True) for job in jobs]
        cases=[]
        for job,future in zip(jobs,futures,strict=True):
            cases.append(future.result())
            print(job,flush=True)
    rows=[r for item in cases for r in item.pop('rows')]
    result=dict(design_sha256=sha256(DESIGN_FILE.read_bytes()).hexdigest(),cases=cases,rows=rows)
    (HERE/'bridge-results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
