"""Predeclared charged-pilot allocation replay on the archived modular cut.

The decision rule receives just product coefficients/indices and its simulated
pilot observations. Independent main samples yield the conditional risk computed
from the simulator moments, without Monte Carlo noise from the main samples.
"""
from __future__ import annotations

import hashlib
import heapq
import json
import math
from pathlib import Path

import numpy as np

from allocation_analysis import minimax_shots

ROOT = Path(__file__).resolve().parents[1]
DIRECTORY = ROOT / "benchmark/results/allocation-analysis"
OUTPUT = DIRECTORY / "pilot.json"
DESIGN = dict(case="validation-modular-direct-feasible-0", fixed_plan="edge",
              total_shots=12000, pilot_shots_per_setting=[4,8], main_setting_floor=2,
              pilot_repetitions=128, independent_repetition_seed=5368112,
              pair_design="Within each repetition use the same first four pilot draws for both variants. The eight-shot variant takes four more independent observations per setting.",
              estimator="For each setting, with k positive parities in p pilots, use (2k-p)/(p+1), the Beta(1/2,1/2) posterior mean of the signed parity, as a point estimate.",
              decision="Use the floating-point greedy known-means algorithm on squared estimated means to allocate only the remaining budget. Give each main setting two shots first. Pilot outcomes never enter the final observable estimates.",
              primary="Mean conditional target-averaged MSE over the independent pilot draws and its Monte Carlo standard error. Report square root of mean MSE. Lower is better.",
              baselines="Full-budget fixed minimax; minimax with the same main-only budget; full-budget known-means oracle for context.",
              scope="Retrospective simulation on one fixed compiled cut. All 654 settings get fresh independent pilots; no pooling, reuse, or perfect knowledge of deterministic settings.")

def save(data):
    tmp = OUTPUT.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")
    tmp.replace(OUTPUT)

def greedy_from_pilots(products, counts_positive, p, budget, floor):
    # This function's only statistical input is the pilot counts.
    xs = [((2*int(k)-p)/(p+1))**2 for k in counts_positive]
    n = [floor]*len(xs)
    def choice(j):
        weight, ids = products[j]
        best, winner = -1., ids[0]
        second = 1.
        for i in ids:
            x, h = xs[i], n[i]
            f = x+(1-x)/h
            d = (1-x)/((h+1)*(h*x+1-x))
            second *= f
            if d>best:
                winner, best = i,d
        return (-weight*second*best,j,winner)
    heap = [choice(j) for j in range(len(products))]
    heapq.heapify(heap)
    for _ in range(budget-floor*len(xs)):
        _, j, i=heap[0]
        n[i]+=1
        heapq.heapreplace(heap,choice(j))
    assert sum(n)==budget and min(n)>=floor
    return n

def summary(values):
    v=np.array(values)
    m=float(v.mean())
    se=float(v.std(ddof=1)/math.sqrt(len(v)))
    return dict(mean_mse=m,mc_se_mse=se,root_mean_mse=math.sqrt(m),
                delta_method_mc_se_root=se/(2*math.sqrt(m)),
                pilot_mse_quantiles=dict(zip(("p05","p50","p95"),np.quantile(v,[.05,.5,.95]).tolist())))

def main():
    DIRECTORY.mkdir(exist_ok=True,parents=True)
    prior_design = json.loads(OUTPUT.read_text()).get("design") if OUTPUT.exists() else None
    if prior_design is not None and prior_design!=DESIGN:
        raise RuntimeError("existing pilot design differs")
    # Write the design before reading scoring oracles or generating pilot outcomes.
    if not OUTPUT.exists():
        save(dict(design=DESIGN))
    path = ROOT/"benchmark/results/modular-moments.json"
    doc=json.loads(path.read_text())
    targets=doc[DESIGN["fixed_plan"]]
    assert doc["case_id"]==DESIGN["case"] and doc["shot_budget"]==DESIGN["total_shots"]
    products=[]
    means=[]
    slice_by_target={}
    bias2=0.
    for name,t in targets.items():
        start=len(means)
        means.extend(e["mean"] for e in t["experiments"])
        slice_by_target[name]=slice(start,len(means))
        products.extend((c*c/len(targets),[start+i for i in ids]) for c,ids in t["products"])
        bias2+=t["risk"]["bias"]**2/len(targets)
    assert len(means)==654 and sorted(i for _,ids in products for i in ids)==list(range(654))
    # The following evaluator is kept outside the allocation policy.
    targets_by_arity={}
    x=np.square(means)
    for k in sorted({len(ids) for _,ids in products}):
        subset=[(w,ids) for w,ids in products if len(ids)==k]
        ids=np.array([ii for _,ii in subset])
        targets_by_arity[k]=(np.array([w for w,_ in subset]),ids,x[ids],np.prod(x[ids],axis=1))
    def mse(n):
        n=np.asarray(n)
        sampling=sum(w@(np.prod(m+(1-m)/n[ids],axis=1)-base)
                     for w,ids,m,base in targets_by_arity.values())
        return float(bias2+sampling)
    full=DESIGN["total_shots"]
    floor=DESIGN["main_setting_floor"]
    budget={p:full-p*len(means) for p in DESIGN["pilot_shots_per_setting"]}
    fixed=json.loads((DIRECTORY/"allocations.json").read_text())["edge/minimax"]
    full_minimax=mse([v for n in targets for v in fixed[n]])
    main_minimax={p:mse(minimax_shots(products,b,floor)) for p,b in budget.items()}
    rows={p:[] for p in budget}
    probs=(np.array(means)+1)/2
    for seed in np.random.SeedSequence(DESIGN["independent_repetition_seed"]).spawn(DESIGN["pilot_repetitions"]):
        rng=np.random.default_rng(seed)
        positives=np.zeros(len(means),dtype=int)
        previous=0
        for p,b in budget.items():
            positives+=rng.binomial(p-previous,probs)
            n=greedy_from_pilots(products,positives,p,b,floor)
            rows[p].append(dict(conditional_mse=mse(n),
                           main_target_shots={name:sum(n[s]) for name,s in slice_by_target.items()}))
            previous=p
    result=dict(design=DESIGN,code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                moments_sha256=hashlib.sha256(path.read_bytes()).hexdigest(), fixed_minimax_full_budget_mse=full_minimax,
                oracle_full_budget_mse=json.loads((DIRECTORY/"oracle.json").read_text())["plans"]["edge"]["mean_mse"],
                variants={})
    for p,b in budget.items():
        vals=[r["conditional_mse"] for r in rows[p]]
        out=summary(vals)
        out.update(pilot_cost=full-b,main_budget=b,charged_minimax_mse=main_minimax[p],
                   mean_mse_minus_full_minimax=out["mean_mse"]-full_minimax,
                   mean_mse_minus_charged_minimax=out["mean_mse"]-main_minimax[p],
                   wins_against_full_minimax=sum(v<full_minimax for v in vals),
                   repetitions=rows[p])
        result["variants"][str(p)]=out
        print(p,{k:v for k,v in out.items() if k!="repetitions"},flush=True)
    save(result)

if __name__=="__main__":
    main()
