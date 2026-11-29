"""Predeclared pilot pooling for exactly equal compiled parity settings."""
from __future__ import annotations

from collections import Counter
import hashlib
import json
import math
from pathlib import Path
from unittest.mock import patch

import numpy as np
from pilot_allocation import DIRECTORY, ROOT, greedy_from_pilots, summary
from allocation_analysis import minimax_shots, oracle_variance
from modular_moments import circuit_key, parity_mean
from wqcc_planner import engine, participant
from wqcc_planner.benchmark import load_suite
from wqcc_planner.bundle import plan_bundle

OUTPUT = DIRECTORY / "grouped-pilot.json"
DESIGN = dict(case="validation-modular-direct-feasible-0",
              choices={"primary":"structured_cut","magnetization_z":"direct"},
              shot_budget=12000, pilots_per_equivalence_class=[4,8], main_setting_floor=2,
              pilot_repetitions=128, independent_repetition_seed=7286231,
              grouping="Use the documented compiled circuit key including parity mask, ordered native operations, parameters, physical wire indices and classical measurement destinations. No noisy means are available during grouping. Verify operation support and means by class.",
              decisions="One independent binomial pilot sample per exact physical class. Broadcast the class pilot counts to its member settings, use the signed-parity Beta(1/2,1/2) posterior mean and greedy known-means allocation on that pilot estimate only. All main records remain disjoint; pilots are never included in main sums.",
              pairing="Within a replicate the first four class pilots are shared; the eight-pilot variant receives four additional independent samples per class.",
              primary="Mean conditional target-averaged MSE at 12,000 total shots over independent pilots and its Monte Carlo standard error. Report square root of mean MSE. Compare full-budget fixed minimax and same-main-budget fixed minimax.")

def save(value):
    temp=OUTPUT.with_suffix(".tmp")
    temp.write_text(json.dumps(value,indent=2,allow_nan=False)+"\n")
    temp.replace(OUTPUT)

def rebuild_groups():
    validation=ROOT/"benchmark/results/validation"
    case=next(c for c in load_suite(validation/"suite/manifest.json") if c.case_id==DESIGN["case"])
    choices=DESIGN["choices"]
    archived=json.loads((validation/"cases"/(case.case_id+".json")).read_text())
    assert choices==archived["plans"]["edge"]["choices"]
    def fixed(target,allocation,limits):
        return engine.plan(target,choices[target.metadata["target_name"]],allocation,limits=limits)
    with patch.object(participant,"build_plan",fixed):
        bundle=plan_bundle(case.instance,"participant")
    seen,groups,mapping,blocks={},[],[],{}
    for name,prepared in bundle.target_plans.items():
        start=len(mapping)
        for idx,e in enumerate(prepared.experiments):
            key=circuit_key(e.circuit,e.parity_mask)
            if key not in seen:
                seen[key]=len(groups)
                active=sorted({q for op,_,qs,_ in key[1] if op!="barrier" for q in qs})
                groups.append(dict(circuit=e.circuit,parity_mask=e.parity_mask,active_physical_wires=active,
                                   key_sha256=hashlib.sha256(repr(key).encode()).hexdigest(), members=[]))
            group=seen[key]
            groups[group]["members"].append(dict(target=name,experiment=idx,flat_index=len(mapping)))
            mapping.append(group)
        blocks[name]=slice(start,len(mapping))
    return case,bundle,groups,np.array(mapping),blocks

def main():
    DIRECTORY.mkdir(parents=True,exist_ok=True)
    if OUTPUT.exists():
        assert json.loads(OUTPUT.read_text())["design"]==DESIGN
    else:
        save(dict(design=DESIGN))
    case,bundle,groups,mapping,blocks=rebuild_groups()
    # Only after forming equivalence classes, consult moments for independent
    # verification of all rows, simulation of class pilots and scoring.
    src=ROOT/"benchmark/results/modular-moments.json"
    doc=json.loads(src.read_text())
    targets=doc["edge"]
    mu=[]
    products=[]
    biases=[]
    for name,t in targets.items():
        prepared=bundle.target_plans[name]
        assert [(c,ids) for c,ids in t["products"]]==prepared.products
        assert [r["n"] for r in t["experiments"]]==[e.shots for e in prepared.experiments]
        start=len(mu)
        mu.extend(r["mean"] for r in t["experiments"])
        products.extend((c*c/len(targets),[start+i for i in ids]) for c,ids in t["products"])
        biases.append(t["risk"]["bias"])
    assert len(mu)==len(mapping)==654 and doc["shot_budget"]==DESIGN["shot_budget"]
    class_means=[]
    for group in groups:
        recomputed=parity_mean(group.pop("circuit"),group["parity_mask"],case.instance.base.hardware)
        truth=[mu[m["flat_index"]] for m in group["members"]]
        assert max(truth)==min(truth) and math.isclose(recomputed,truth[0],abs_tol=1e-13,rel_tol=0)
        class_means.append(recomputed)
    bias2=float(np.mean(np.square(biases)))
    xs=np.square(mu)
    def mse(counts):
        return float(bias2+oracle_variance(products,xs,counts))
    main_budget={p:DESIGN["shot_budget"]-len(groups)*p for p in DESIGN["pilots_per_equivalence_class"]}
    fixed=json.loads((DIRECTORY/"allocations.json").read_text())["edge/minimax"]
    full=mse([n for name in targets for n in fixed[name]])
    charged={p:mse(minimax_shots(products,b)) for p,b in main_budget.items()}
    rows={p:[] for p in main_budget}
    probabilities=(1+np.array(class_means))/2
    for seed in np.random.SeedSequence(DESIGN["independent_repetition_seed"]).spawn(DESIGN["pilot_repetitions"]):
        rng=np.random.default_rng(seed)
        positive_counts=np.zeros(len(groups),dtype=int)
        previous=0
        for p,b in main_budget.items():
            positive_counts+=rng.binomial(p-previous,probabilities)
            main_counts=greedy_from_pilots(products,positive_counts[mapping],p,b,DESIGN["main_setting_floor"])
            rows[p].append(dict(conditional_mse=mse(main_counts),
                                main_target_shots={name:sum(main_counts[sl]) for name,sl in blocks.items()}))
            previous=p
    result=dict(design=DESIGN,code_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                moments_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),
                settings=len(mapping),equivalence_classes=len(groups),
                group_size_histogram=dict(sorted(Counter(len(g["members"]) for g in groups).items())),
                full_budget_fixed_minimax_mse=full,groups=groups,variants={})
    for p,b in main_budget.items():
        values=[r["conditional_mse"] for r in rows[p]]
        stat=summary(values)
        stat.update(pilot_cost=DESIGN["shot_budget"]-b,main_budget=b,
                    charged_minimax_mse=charged[p],mean_mse_minus_full_minimax=stat["mean_mse"]-full,
                    mean_mse_minus_charged_minimax=stat["mean_mse"]-charged[p],
                    wins_against_full_minimax=sum(v<full for v in values),repetitions=rows[p])
        result["variants"][str(p)]=stat
        print(p,len(groups),{k:v for k,v in stat.items() if k!="repetitions"},flush=True)
    save(result)

if __name__=="__main__":
    main()
