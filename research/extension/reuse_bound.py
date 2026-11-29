"""Finite-shot Efron--Stein variance bounds for the pooled WQCC estimator."""
from collections import Counter, defaultdict
from fractions import Fraction
import heapq
import json
from math import fsum
from pathlib import Path

import numpy as np
from c2_reuse import Population, load_records


def collect_coefficients(targets):
    result=[]
    for target in targets:
        coefficients=defaultdict(list)
        for coefficient, word in target:
            coefficients[tuple(sorted(word))].append(coefficient)
        result.append({word:fsum(parts) for word,parts in coefficients.items() if fsum(parts)})
    return result


def squared_slopes(canonical, classes):
    slopes=np.zeros((len(canonical),classes))
    floors=np.full(classes,2,int)
    for t,polynomial in enumerate(canonical):
        for word,coefficient in polynomial.items():
            for g,degree in Counter(word).items():
                slopes[t,g]+=abs(coefficient)*degree
                floors[g]=max(floors[g],degree)
    return slopes**2, floors


def exact_integer_ledger(weights, budget, floors):
    """Largest next decrease, compared as rational numbers from binary weights."""
    counts=list(map(int,floors))
    if sum(counts)>budget:
        raise ValueError("Budget below physical and multiplicity floors")
    a=[Fraction.from_float(float(weight)) for weight in weights]
    marginal=lambda g: a[g]/(counts[g]*(counts[g]+1))
    heap=[(-marginal(g),g) for g in range(len(counts))]
    heapq.heapify(heap)
    for _ in range(budget-sum(counts)):
        _,g=heap[0]
        counts[g]+=1
        heapq.heapreplace(heap,(-marginal(g),g))
    # An admissible transfer cannot reduce cost. This verifies global optimality
    # for the separable convex integer objective, including the floor constraints.
    spent=[a[g]/(n*(n-1)) for g,n in enumerate(counts) if n>floors[g]]
    if spent:
        assert min(spent)>=max(marginal(g) for g in range(len(counts)))
    return np.array(counts)


def main():
    check = collect_coefficients([[(2.,(0,0,1)),(-1.,(1,0,0))]])
    check_squared, check_floor = squared_slopes(check,2)
    assert np.array_equal(check_squared,np.array([[4.,1.]]))
    check_ledger = exact_integer_ledger(check_squared[0],12,check_floor)
    check_cost = sum(check_squared[0]/check_ledger)
    assert check_cost == min(4./n + 1./(12-n) for n in range(2,11))
    doc,archive,mu,_,targets,_,bias=load_records()
    canonical=collect_coefficients(targets)
    squared,floors=squared_slopes(canonical,len(mu))
    budget=doc['shot_budget']
    weights=np.mean(squared,axis=0)
    n=exact_integer_ledger(weights,budget,floors)
    pool=Population(targets,mu)
    prior=json.loads(Path(__file__).with_name("c2-results.json").read_text())
    def evaluate(ledger):
        ledger=np.array(ledger)
        assert int(sum(ledger))==budget
        per_target_free=np.sum(squared/ledger,axis=1)
        per_target_with_mu=np.sum(squared*(1-mu**2)/ledger,axis=1)
        variance=np.diag(pool.covariance(ledger))
        assert np.all(variance <= per_target_with_mu+1e-12)
        assert np.all(per_target_with_mu <= per_target_free+1e-12)
        return dict(shots=ledger.tolist(),free_variance_upper=float(np.mean(per_target_free)),
                    with_means_variance_upper=float(np.mean(per_target_with_mu)),
                    mean_variance=float(np.mean(variance)),mean_mse=float(np.mean(variance+bias*bias)),
                    variance_by_target=variance.tolist(),mse_by_target=(variance+bias*bias).tolist(),
                    free_upper_by_target=per_target_free.tolist(),
                    with_means_upper_by_target=per_target_with_mu.tolist())
    plans={"optimal_free_envelope":evaluate(n)}
    for k,v in prior['baseline'].items(): plans[k]=evaluate(v['class_shots'])
    mu_weighted=weights*(1-mu**2)
    plans["optimal_mean_weighted_envelope_hindsight"]=evaluate(exact_integer_ledger(mu_weighted,budget,floors))
    direct=doc['grouped']['shared']
    output=dict(case=doc['case_id'],physical_shots=budget,
                classes=len(mu),degree_safe_floor=int(max(floors)),
                monomials_per_target=[len(p) for p in canonical],
                positive_slopes_per_target=np.sum(squared>0,axis=1).tolist(),
                mean_squared_bias=float(np.mean(bias*bias)),
                certified_by="Optimality of the distribution-free envelope ledger checked with exact rational marginal comparisons for the supplied floating-point weights and all feasible single-shot transfers.",
                plans=plans,shared_direct=dict(mean_mse=float(np.mean([r['mse'] for r in direct.values()])),
                          mean_variance=float(np.mean([r['variance'] for r in direct.values()])),
                          variance_upper=1/budget),
                original_disjoint_minimax_mse=archive['full_budget_fixed_minimax_mse'])
    Path(__file__).with_name('reuse_bound.json').write_text(json.dumps(output,indent=2,allow_nan=False)+"\n")
    for k,v in plans.items():
        print(k,v['free_variance_upper'],v['with_means_variance_upper'],v['mean_variance'],v['mean_mse'])
    print('direct',output['shared_direct'])


if __name__=="__main__":
    main()
