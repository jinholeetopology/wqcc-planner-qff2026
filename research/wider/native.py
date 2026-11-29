"""Replay original modular cases and compare frozen native pair partitions at 12,000 shots."""
from __future__ import annotations

from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from copy import deepcopy
from dataclasses import replace
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
import json
from math import fsum, prod
import os
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
EXT = HERE.parent / "extension"
sys.path.insert(0, str(EXT))
from c2_reuse import LedgerObjective, Population, RESULTS
from modular_moments import IDEAL, circuit_key, engine, parity_mean, z_terms
from qiskit import QuantumCircuit
from qiskit.quantum_info import Statevector
from qiskit_aer import AerSimulator
from wqcc_planner.benchmark import case_from_spec
import numpy as np

DESIGN = HERE / 'native-design.json'
NAMES = ('primary', 'magnetization_z')


def pairs_of(wires):
    if not wires:
        yield ()
        return
    q, *rest = wires
    for j, p in enumerate(rest):
        for others in pairs_of(rest[:j] + rest[j+1:]):
            yield ((q, p),) + others


def layout_summaries(request):
    n = request.base.circuit.num_qubits
    edges = Counter()
    for ins in request.base.circuit.data:
        if len(ins.qubits) == 2:
            edges[tuple(sorted(request.base.circuit.find_bit(q).index for q in ins.qubits))] += 1
    plain = tuple((i,i+1) for i in range(0,n,2))
    matched = min(pairs_of(list(range(n))),
                  key=lambda pairs: (-sum(edges[pair] for pair in pairs), pairs != plain, pairs))
    return plain, matched, edges


def primary_instance(request,pairs):
    original = request.target_instance('primary')
    ordered = [q for pair in pairs for q in pair]
    if ordered == list(range(len(ordered))):
        return original
    mapping = [ordered.index(q) for q in range(len(ordered))]
    circuit = QuantumCircuit(len(ordered))
    circuit.compose(original.circuit,qubits=mapping,inplace=True)
    observable = original.observable.apply_layout(mapping, num_qubits=len(ordered))
    return replace(original,circuit=circuit,observable=observable)


def design_cut(request, pairs):
    primary = engine.plan(primary_instance(request,pairs), 'structured_cut', 'coefficient')
    secondary = engine.plan(request.target_instance('magnetization_z'), 'direct','coefficient')
    streams, keys, terms = [], {}, []
    for plan in (primary,secondary):
        mapping = []
        for e in plan.experiments:
            k = circuit_key(e.circuit,e.parity_mask)
            if k not in keys:
                keys[k] = len(streams)
                streams.append(e)
            mapping.append(keys[k])
        terms.append([(plan.constant,())] +
                     [(c,tuple(mapping[i] for i in indices)) for c,indices in plan.products])
    obj = LedgerObjective.symmetric_prior(terms,len(streams))
    degree = max(max(Counter(w).values(),default=0) for target in terms for _,w in target)
    ledger, cert = obj.solve(request.base.shots,floor=max(2,degree))
    assert sum(ledger) == request.base.shots
    return streams, terms, ledger, dict(classes=len(streams), rows=sum(len(p.experiments) for p in (primary,secondary)),
                                        recipes=len(primary.products), ledger=ledger.tolist(),
                                        design_relative_gap=cert['relative_gap'])


class Evaluator:
    def __init__(self, profile, n):
        self.profile = profile
        self.simulator = AerSimulator(method='density_matrix',noise_model=engine._noise_model(profile,n),
                                      max_parallel_threads=1)
        self.tables = {}
        self.signed = {}

    def terminal(self, circ):
        # Native terminal measurements can be reordered across other wires but not
        # across a later gate on the same wire. Check that property explicitly.
        bare = QuantumCircuit(circ.num_qubits)
        mapping = {}
        measured = set()
        for ins in circ.data:
            name = ins.operation.name
            if name == 'barrier':
                continue
            qs = [circ.find_bit(q).index for q in ins.qubits]
            if name == 'measure':
                bit = circ.find_bit(ins.clbits[0]).index
                if bit in mapping or qs[0] in measured:
                    return None
                mapping[bit] = qs[0]
                measured.add(qs[0])
            elif name == 'reset' or measured.intersection(qs) or ins.clbits:
                return None
            else:
                bare.append(ins.operation, qs)
        key = circuit_key(bare,0)
        if key not in self.tables:
            bare.save_probabilities()
            result = self.simulator.run(bare,shots=1).result()
            assert result.success
            probabilities = np.asarray(result.data(0)['probabilities'])
            assert np.isclose(probabilities.sum(),1,atol=1e-11)
            self.tables[key] = probabilities
        probabilities = self.tables[key]
        def moment(mask):
            assert not (mask >> circ.num_clbits)
            # QPD destination bits unused in this recipe stay at zero.
            selected = [q for bit,q in mapping.items() if mask & (1<<bit)]
            physical = sum(1<<q for q in selected)
            attenuation = prod(1-2*self.profile.readout_error*(1+.1*q) for q in selected)
            return attenuation * fsum(float(p) * (-1 if (z&physical).bit_count()%2 else 1)
                                      for z,p in enumerate(probabilities))
        return moment

    def expectation(self, e):
        key = circuit_key(e.circuit,e.parity_mask)
        if key not in self.signed:
            # Use the reference signed-density instrument for small fragments;
            # native direct circuits can be wider and have terminal readout.
            active = {e.circuit.find_bit(q).index for ins in e.circuit.data if ins.operation.name!='barrier'
                      for q in ins.qubits}
            terminal = self.terminal(e.circuit) if len(active)>2 else None
            self.signed[key] = (terminal(e.parity_mask) if terminal else
                                parity_mean(e.circuit,e.parity_mask,self.profile))
        return self.signed[key]


def scores(mean, variance, ideal):
    mean = np.asarray(mean)
    bias = mean-ideal
    variance = np.asarray(variance)
    mse = bias*bias+variance
    return dict(mean=mean.tolist(),bias=bias.tolist(),variance=variance.tolist(),
                mse_by_target=mse.tolist(),mse=float(np.mean(mse)))


def shared_direct(request, ideal, noisy, no_noise):
    a = request.base.circuit.copy()
    a.measure_all()
    compiled, = engine._compile([a],request.base)
    terms = [z_terms(request.targets[name]) for name in NAMES]
    results = []
    for ev in [no_noise,noisy]:
        moment = lru_cache(None)(ev.terminal(compiled))
        mean = [fsum(c*moment(j) for c,j in target) for target in terms]
        second = [fsum(c*d*moment(i^j) for c,i in target for d,j in target) for target in terms]
        results.append((mean,np.asarray(second)-np.square(mean)))
    assert np.allclose(results[0][0],ideal,atol=1e-10,rtol=0)
    mean, variance = results[1]
    counts = Counter(tuple(sorted(compiled.find_bit(q).index for q in ins.qubits))
                     for ins in compiled.data if ins.operation.name=='cx')
    return dict(**scores(mean, variance/request.base.shots, ideal),
                edge_cx={f'{a}-{b}':v for (a,b),v in sorted(counts.items())},
                physical_shots=request.base.shots)


def case_result(spec, seed, width, cohort, cfg):
    spec = deepcopy(spec)
    spec['kwargs'].update(seed=seed,n_qubits=width,max_width=width,module_size=width//2)
    spec['case_id'] = f'native-{width}-{seed}'
    request = case_from_spec(spec,shots=cfg['budget_each_action']).instance
    default, matching, edges = layout_summaries(request)
    partitions = {'workbook':default}
    if cohort == 'fresh':
        partitions['matched'] = matching
    plans = {}
    for grouping in set(partitions.values()):
        try:
            plans[grouping] = design_cut(request,grouping)
        except engine.InfeasiblePlan as exc:
            plans[grouping] = str(exc)
    # All decisions including feasibility and integer ledgers are fixed above.
    state = Statevector.from_instruction(request.base.circuit)
    ideal = np.asarray([state.expectation_value(request.targets[name]).real for name in NAMES],float)
    noisy = Evaluator(request.base.hardware,width)
    no_noise = Evaluator(IDEAL,width)
    direct = shared_direct(request,ideal,noisy,no_noise)
    row = dict(cohort=cohort,seed=seed,width=width,ideal=ideal.tolist(),direct=direct,
               logical_interactions={f'{a}-{b}':v for (a,b),v in sorted(edges.items())})
    evaluated = {}
    for name,grouping in partitions.items():
        if grouping not in evaluated:
            candidate = plans[grouping]
            crossing = sum(edges.values()) - sum(edges[p] for p in grouping)
            base = dict(partition=grouping,crossing_gates=crossing)
            if isinstance(candidate,str):
                match = re.search(r'(\d+) QPD terms',candidate)
                result = dict(**base,feasible=False,reason=candidate,mse_with_fallback=direct['mse'],
                              recipes=int(match.group(1)) if match else None)
            else:
                streams,terms,ledger, info = candidate
                def evaluated_means(ev):
                    mu = np.asarray([ev.expectation(e) for e in streams])
                    mean = np.asarray([fsum(c*prod(mu[i] for i in w) for c,w in target)
                                       for target in terms])
                    return mu,mean
                _, ideal_cut = evaluated_means(no_noise)
                assert np.allclose(ideal_cut,ideal,rtol=0,atol=1e-9), (seed,grouping,ideal_cut,ideal)
                mu, mean = evaluated_means(noisy)
                variance = np.diag(Population(terms,mu).covariance(ledger))
                info.update(scores(mean,variance,ideal))
                squared_bias_gain = np.mean(np.square(direct['bias'])-np.square(info['bias']))
                var_cost = np.mean(variance - direct['variance'])
                assert abs(info['mse']-direct['mse']-(var_cost-squared_bias_gain))<1e-12
                result = dict(**base,**info,feasible=True,mse_with_fallback=info['mse'],
                              bias_gain=float(squared_bias_gain),variance_cost=float(var_cost))
            evaluated[grouping] = result
        row[name] = evaluated[grouping]
        observed = row[name]
        assert observed['recipes'] == 6**observed['crossing_gates']
        assert observed['feasible'] == (observed['recipes']<=engine.Limits().max_qpd_terms)
    return row


def summarize(rows, action):
    valid = [r for r in rows if r[action]['feasible']]
    diff = [r[action]['mse_with_fallback']-r['direct']['mse'] for r in rows]
    avg = lambda xs: fsum(xs)/len(xs) if xs else None
    return dict(count=len(rows),feasible=len(valid),wins=sum(x < -1e-12 for x in diff),
                losses=sum(x>1e-12 for x in diff),
                mean_direct=avg([r['direct']['mse'] for r in rows]),
                mean_policy=avg([r[action]['mse_with_fallback'] for r in rows]),
                mean_difference=avg(diff),
                conditional_bias_gain=avg([r[action]['bias_gain'] for r in valid]),
                conditional_variance_cost=avg([r[action]['variance_cost'] for r in valid]),
                conditional_gap=avg([r[action]['mse']-r['direct']['mse'] for r in valid]))


def main():
    config = json.loads(DESIGN.read_text())
    digest = sha256(DESIGN.read_bytes()).hexdigest()
    doc = json.loads((RESULTS/'validation/suite/manifest.json').read_text())
    spec = next(w for w in doc['provenance']['specifications'] if w['case_id']==config['template'])
    cases = [('archive',6,s) for s in config['archived_six']]
    cases.extend(('fresh', int(width), seed) for width,seeds in config['seeds'].items() for seed in seeds)
    outcomes = {}
    with ProcessPoolExecutor(max_workers=int(os.environ.get('WQCC_NATIVE_WORKERS','3'))) as pool:
        jobs = {pool.submit(case_result,spec,seed,width,cohort,config):(cohort,width,seed)
                for cohort,width,seed in cases}
        for job in as_completed(jobs):
            args = jobs[job]
            row = job.result()
            outcomes[args] = row
            print(*args, {p:r['feasible'] for p,r in row.items() if p in ('workbook','matched')}, flush=True)
    rows = [outcomes[args] for args in cases]
    old = {r['seed']:r for r in json.loads((EXT/'c2-holdout.json').read_text())['cases']}
    for row in rows:
        if row['seed'] in old:
            legacy = old[row['seed']]
            assert row['workbook']['feasible'] == legacy['cut_feasible']
            assert abs(row['direct']['mse']-legacy['direct_shared_mse']) < 1e-10
            assert abs(row['workbook']['mse_with_fallback']-legacy['with_fallback_mse']) < 1e-10
    original = json.loads((EXT/'c2-results.json').read_text())
    assert abs(rows[0]['workbook']['mse']-original['baseline']['Jeffreys design, no pilots']['pooled'])<1e-10
    summary = {f'{width}-{action}':summarize([r for r in rows if r['cohort']=='fresh' and r['width']==width],action)
               for width in (6,8) for action in ('workbook','matched')}
    result = dict(design_sha256=digest,targets=NAMES,cases=rows,summary=summary)
    (HERE/'native-results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps(summary,indent=2))


if __name__=='__main__':
    main()
