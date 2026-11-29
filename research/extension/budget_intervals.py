"""Risk as a function of ledger replication on the eight archived hotspot circuits."""
from collections import Counter
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "benchmark"))
from followup import SHOTS, allocate_shots, case_from_spec, fresh_profiles, pool_for
from modular_moments import circuit_key, parity_mean, replication_risk
import numpy as np


def projected_risk(plan, means, counts, ideal):
    record = dict(constant=plan.constant, risk={"ideal": ideal}, products=plan.products,
                  experiments=[{"mean": m} for m in means])
    return replication_risk(record, counts)


def winning_integer_ranges(delta, limit=100):
    multipliers = range(1, limit + 1)
    groups = []
    for k in multipliers:
        gap = np.polynomial.polynomial.polyval(1/k, delta)
        state = "cut" if gap < -1e-12 else "direct" if gap > 1e-12 else "tie"
        if not groups or groups[-1]["winner"] != state:
            groups.append(dict(start=k, end=k, winner=state))
        else:
            groups[-1]["end"] = k
    return groups


def summarize_case(spec, original, population):
    instance = case_from_spec(spec, shots=SHOTS).instance
    target_names = list(instance.targets)
    pools = pool_for(instance)
    output = {}
    for label, rates in fresh_profiles(instance.base.hardware).items():
        means = {}
        moment_cache = {}
        for name, pool in zip(target_names, pools, strict=True):
            for candidate in pool:
                plan = candidate["plan"]
                vector = []
                for exp in plan.experiments:
                    key = circuit_key(exp.circuit, exp.parity_mask)
                    if key not in moment_cache:
                        moment_cache[key] = parity_mean(exp.circuit,exp.parity_mask,
                                                        instance.base.hardware,edge_rates=rates)
                    vector.append(moment_cache[key])
                means[name, plan.strategy] = vector
        curves = {}
        for candidates in product(*pools):
            plans = [c["plan"] for c in candidates]
            weights = [e.weight for p in plans for e in p.experiments]
            counts = allocate_shots(weights, SHOTS, 2)
            start = 0
            polys = []
            for name, p in zip(target_names, plans, strict=True):
                end = start + len(p.experiments)
                polys.append(projected_risk(p, means[name,p.strategy], counts[start:end],
                                            original["ideal"][name]) / len(plans))
                start = end
            assert start == len(counts)
            key = "|".join(p.strategy for p in plans)
            curve = np.array([0.0])
            for a in polys:
                curve = np.polynomial.polynomial.polyadd(curve, a)
            assert abs(sum(curve) - population[label]["pairs"][key]["mse"]) < 1e-10
            curves[key] = curve
        direct = curves["direct|direct"]
        assert len(direct) == 2
        results = {}
        for key, curve in curves.items():
            delta = np.polynomial.polynomial.polysub(curve,direct)
            assert np.all(delta[2:] >= 0)
            results[key] = dict(curve=curve.tolist(), gap=delta.tolist(),
                                integer_ranges=winning_integer_ranges(delta))
        output[label] = results
    return output


def counterexample():
    m = Fraction(6,25)
    y = Fraction(1,16)
    x = m*m
    a = (x-y)**2
    b = 4*x*(1-x) - (1-y*y)
    c = 4*(1-x)**2
    def gap(n):
        return a + b/n + c/(n*n)
    checkpoints = {n: gap(n) for n in (4,6,12000,32438,32440,40000)}
    assert checkpoints[4] > 0 > checkpoints[6] and checkpoints[32438] < 0 < checkpoints[32440]
    # At the boundaries compare the exact counts law against the polynomial.
    for n in checkpoints:
        separate = (x-y)**2 + (x+(1-x)/(n//2))**2 - x*x
        direct = (1-y*y)/n
        assert separate - direct == gap(n)
    return dict(a=str(a), b=str(b), c=str(c), even_budget_wins=[6,32438],
                checkpoints={n:str(g) for n,g in checkpoints.items()})


def main():
    folder = ROOT / "benchmark/results/followup"
    population = json.loads((folder/"population.json").read_text())["cases"]
    design = json.loads((folder/"design.json").read_text())
    cases = {}
    counts = Counter()
    for spec in design["specs"]:
        case_id = spec["case_id"]
        run = json.loads((folder/(case_id+".json")).read_text())
        cases[case_id] = summarize_case(spec, run, population[case_id])
        for pairs in cases[case_id].values():
            for name, record in pairs.items():
                if name != "direct|direct":
                    states = [g["winner"] for g in record["integer_ranges"]]
                    counts[" > ".join(states)] += 1
    result = dict(case_curves=cases, arc_counts=counts, exact_witness=counterexample(),
                  scope="Eight archived four-qubit circuits; two fixed matched profiles. "
                        "One hundred integer replications of each original 12,000-shot ledger. "
                        "Root-risk ties use absolute tolerance 1e-12 on MSE differences.")
    Path(__file__).with_name("budget_intervals.json").write_text(json.dumps(result,indent=2)+"\n")
    print(counts, result["exact_witness"])


if __name__ == "__main__":
    main()
