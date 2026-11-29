"""Integer minimax shot allocation for independent disjoint parity products.

Run with the project's Python from any directory. The retrospective case replay
holds each compiled target plan fixed and uses the original five sampling seeds.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
from fractions import Fraction
import heapq
import itertools
import json
import math
import os
from pathlib import Path
from statistics import mean
import sys
from unittest.mock import patch

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"
os.environ["QISKIT_PARALLEL"] = "FALSE"
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))
import numpy as np
from wqcc_planner import participant
from wqcc_planner.benchmark import load_suite, write_json
from wqcc_planner.bundle import execute_bundle, plan_bundle, validate_bundle
from wqcc_planner.engine import plan

Product = tuple[float, list[int]]


def worst_variance(products: list[Product], shots: list[int]) -> float:
    """Each weight is its squared product coefficient times its target weight."""
    return math.fsum(weight / min(shots[i] for i in ids) for weight, ids in products if ids)


def minimax_shots(products: list[Product], budget: int, minimum: int = 2,
                  *, n_experiments: int | None = None) -> list[int]:
    """Minimize sum of weight / min(shots of active product factors).

    All settings, even known deterministic ones, cost at least the minimum.
    Indices absent from products have no variance cost. Products must be disjoint.
    """
    if minimum < 1 or budget < 0 or int(budget) != budget or int(minimum) != minimum:
        raise ValueError("budget must be nonnegative and the minimum positive, both integers")
    used = [i for _, ids in products for i in ids]
    count = max(used, default=-1) + 1 if n_experiments is None else n_experiments
    if count < 0 or any(not 0 <= i < count for i in used) or len(used) != len(set(used)):
        raise ValueError("product factors must index distinct experiments in range")
    if any(not math.isfinite(weight) or weight < 0 for weight, _ in products):
        raise ValueError("product weights must be finite and nonnegative")
    spare = budget - minimum * count
    if spare < 0:
        raise ValueError("budget is below the setting-count floor")
    shots = [minimum] * count
    if not count:
        return shots
    by_size = defaultdict(list)
    for j, (weight, ids) in enumerate(products):
        if ids and weight:
            by_size[len(ids)].append(j)

    # For fixed arity, increments have equal shot cost. Each product's sequence
    # of successive marginal decreases is nonincreasing.
    orders = {}
    curves = {}
    for arity, group in sorted(by_size.items()):
        heap = [(-products[j][0] / (minimum * (minimum + 1)), j, minimum) for j in group]
        heapq.heapify(heap)
        order = []
        gains = [0.]
        for _ in range(spare // arity):
            neg_gain, j, old = heapq.heappop(heap)
            order.append(j)
            gains.append(gains[-1] - neg_gain)
            new = old + 1
            heapq.heappush(heap, (-products[j][0] / (new * (new + 1)), j, new))
        orders[arity] = order
        curves[arity] = np.array(gains)

    # Capacity is an upper limit. Enumerate package counts in each new class,
    # retaining the best gain achievable by the preceding classes.
    back = {}
    value = np.zeros(spare + 1)
    for level, (arity, curve) in enumerate(curves.items()):
        if level == 0:
            best_k = np.arange(spare + 1, dtype=int) // arity
            value = curve[best_k]
        else:
            best = value.copy()
            best_k = np.zeros(spare + 1, dtype=int)
            for k in range(1, len(curve)):
                cost = k * arity
                gain = value[:-cost] + curve[k]
                better = gain > best[cost:]
                np.copyto(best[cost:], gain, where=better)
                np.copyto(best_k[cost:], k, where=better)
            value = best
        back[arity] = best_k
    remaining = spare
    for arity in reversed(curves):
        k = int(back[arity][remaining])
        for j in orders[arity][:k]:
            for i in products[j][1]:
                shots[i] += 1
        remaining -= k * arity
    # A partly completed increment cannot change the objective. If no product
    # has positive weight, every allocation consistent with the floor is optimal.
    if remaining:
        shots[0] += remaining
    assert sum(shots) == budget and min(shots) >= minimum
    return shots


def exhaustive_checks():
    cases = [
        ([(1., [0]), (4., [1])], 2),
        ([(.7, [0]), (1.1, [1, 2]), (.6, [3, 4, 5])], 6),
        ([(.7, [0, 1]), (.2, [2, 3])], 4),
        ([(.8, [0]), (1.4, [1, 2])], 4),
        ([(0., [0, 1])], 2),
    ]
    tested = compared = 0
    for products, count in cases:
        for extra in range(8):
            spent = 2 * count + extra
            # Stars and bars enumerates every feasible allocation once.
            brute = math.inf
            for bars in itertools.combinations(range(extra + count - 1), count - 1):
                breaks = (-1, *bars, extra + count - 1)
                shots = [b - a + 1 for a, b in zip(breaks, breaks[1:])]
                assert sum(shots) == spent and min(shots) >= 2
                brute = min(brute, worst_variance(products, shots))
                compared += 1
            chosen = minimax_shots(products, spent, n_experiments=count)
            assert math.isclose(worst_variance(products, chosen), brute, rel_tol=1e-13)
            tested += 1
    return dict(instances=tested, allocations_enumerated=compared)


def certify_fixed_case(products, shots, minimum=2):
    """Independent exact rational certificate for the archived one/two-arity plans."""
    groups = defaultdict(list)
    cost = Fraction(0)
    for weight, ids in products:
        if ids and weight:
            rate = Fraction.from_float(weight)
            groups[len(ids)].append(rate)
            cost += rate / min(shots[i] for i in ids)
    spare = sum(shots) - len(shots) * minimum
    curves = {}
    for arity, weights in groups.items():
        current = sum(weights, Fraction(0)) / minimum
        costs = [current]
        heap = [(-w / (minimum * (minimum + 1)), j, minimum) for j,w in enumerate(weights)]
        heapq.heapify(heap)
        for _ in range(spare // arity):
            decrease, j, h = heapq.heappop(heap)
            current += decrease
            costs.append(current)
            h += 1
            heapq.heappush(heap, (-weights[j] / (h * (h + 1)), j, h))
        curves[arity] = costs
    arities = sorted(curves)
    if len(arities) == 1:
        k, = arities
        optimum = curves[k][-1]
        examined = 1
    elif len(arities) == 2:
        a, b = arities
        examined = spare // b + 1
        optimum = min(curves[b][h] + curves[a][(spare-b*h)//a] for h in range(examined))
    else:
        raise ValueError("this exact certificate handles one or two active arities")
    assert optimum == cost, "integer solution failed its exact-arithmetic certificate"
    return dict(verified=True, class_splits_checked=examined,
                objective_numerator=str(cost.numerator),
                objective_denominator=str(cost.denominator))


def oracle_variance(products, means_squared, counts):
    total = 0
    for weight, ids in products:
        base = math.prod(means_squared[i] for i in ids)
        second = math.prod(means_squared[i] + (1-means_squared[i])/counts[i] for i in ids)
        total += weight*(second-base)
    return total


def oracle_shots(products, means_squared, budget, minimum=2, *, risk_curve=None,
                 squared_bias=Fraction(0)):
    """Exact rational greedy minimizer when the parity means are known.

    Supply fractions for both the weighted squared coefficients and squared means.
    The method is for fixed disjoint products with fresh independent setting samples.
    """
    count = len(means_squared)
    assert all(isinstance(x, Fraction) and 0 <= x <= 1 for x in means_squared)
    assert all(isinstance(w, Fraction) and w >= 0 for w,_ in products)
    ids = [i for _, ii in products for i in ii]
    assert len(set(ids)) == len(ids) and all(0<=i<count for i in ids)
    if minimum < 1 or budget < count*minimum:
        raise ValueError("too few shots for the requested minimum")
    n = [minimum] * count
    if not count:
        return n

    def next_increment(j):
        w, ii = products[j]
        def relative_gain(i):
            x, h = means_squared[i], n[i]
            return (1-x) / ((h+1)*(h*x+1-x))
        i = max(ii, key=relative_gain)
        second = math.prod(means_squared[k]+(1-means_squared[k])/n[k] for k in ii)
        return (-w * second * relative_gain(i), j, i)

    heap = [next_increment(j) for j,(w,ii) in enumerate(products) if w and ii]
    heapq.heapify(heap)
    if risk_curve is not None:
        current = squared_bias + oracle_variance(products,means_squared,n)
        risk_curve.append(float(current))
    for used in range(count*minimum, budget):
        if not heap or not heap[0][0]:
            n[0] += budget-used
            if risk_curve is not None:
                risk_curve.extend([float(current)] * (budget-used))
            break
        negative_gain, j, i = heapq.heappop(heap)
        n[i] += 1
        heapq.heappush(heap,next_increment(j))
        if risk_curve is not None:
            current += negative_gain
            risk_curve.append(float(current))
    return n


def check_oracle():
    # Every admissible allocation is compared as an exact fraction. Includes
    # deterministic, zero-mean and inactive factors and three active arities.
    plans = [([1, 3, 2, 4, 0, 3], [(2,[0,1,2]), (3,[3]), (4,[4,5])]),
             ([0,0,4,4,1], [(1,[0,1]),(2,[2,3]),(1,[4])]),
             ([0,4], [(0,[0]),(1,[1])])]
    tests = tried = 0
    for xs, terms in plans:
        xs = [Fraction(x,4) for x in xs]
        products = [(Fraction(w,5),ii) for w,ii in terms]
        count = len(xs)
        for extra in range(7):
            budget = 2*count+extra
            chosen = oracle_shots(products,xs,budget)
            proposed = oracle_variance(products,xs,chosen)
            for cuts in itertools.combinations(range(extra+count-1),count-1):
                breaks = (-1,*cuts,extra+count-1)
                n = [b-a+1 for a,b in zip(breaks,breaks[1:])]
                assert oracle_variance(products,xs,n) >= proposed
                tried += 1
            tests += 1
    return dict(instances=tests, allocations_enumerated=tried)


def run_oracle(path, output):
    """An optional, final diagnostic. Reading these moments is oracle access."""
    doc = json.loads(path.read_text())
    result = dict(case_id=doc["case_id"], budget=doc["shot_budget"], minimum=2,
                  arithmetic="Exact rational optimizer for supplied binary64 means and product coefficients.",
                  exhaustive_checks=check_oracle(), plans={})
    traces = {}
    stop = 72000
    for key in ("starter","edge"):
        records = doc[key]
        products, squared, spans = [], [], {}
        for name, target in records.items():
            start = len(squared)
            squared.extend(Fraction.from_float(r["mean"])**2 for r in target["experiments"])
            spans[name] = slice(start,len(squared))
            products.extend((Fraction.from_float(c)**2/len(records),[i+start for i in ids])
                            for c,ids in target["products"])
        n = oracle_shots(products,squared,doc["shot_budget"])
        data = {}
        for name,target in records.items():
            span = spans[name]
            terms = [(Fraction.from_float(c)**2, ii) for c,ii in target["products"]]
            variance = float(oracle_variance(terms,squared[span],n[span]))
            archive = [r["n"] for r in target["experiments"]]
            assert math.isclose(float(oracle_variance(terms,squared[span],archive)),
                                target["risk"]["variance"], rel_tol=1e-11)
            bias = target["risk"]["bias"]
            data[name] = dict(counts=n[span],shots=sum(n[span]),bias=bias,
                              variance=variance,mse=bias*bias+variance)
        mean_mse = mean(v["mse"] for v in data.values())
        result["plans"][key] = dict(targets=data, mean_mse=mean_mse, rmse=math.sqrt(mean_mse))
        print("oracle",key, {name:v["shots"] for name,v in data.items()},mean_mse,math.sqrt(mean_mse),flush=True)
        # Store only rounded risks for comparing methods. Gains and all running
        # sums are exact fractions of the supplied binary64 coefficients/moments.
        curve = []
        squared_bias = sum(Fraction.from_float(t["risk"]["bias"])**2 for t in records.values())/len(records)
        oracle_shots(products,squared,stop,risk_curve=curve,squared_bias=squared_bias)
        start = 2*len(squared)
        assert len(curve) == stop-start+1
        assert abs(curve[doc["shot_budget"]-start]-mean_mse) < 1e-14
        traces[key] = (start,curve)
    begin = max(s for s,_ in traces.values())
    shared = doc["grouped"]
    target_names = shared["targets"]
    mean_squared_bias = sum(Fraction.from_float(shared["shared"][name]["bias"])**2
                            for name in target_names)/len(target_names)
    mean_single_variance = sum(Fraction.from_float(shared["covariance_one_shot"][i][i])
                               for i in range(len(target_names)))/len(target_names)
    regimes = {"disjoint":[], "shared": []}
    for budget in range(begin,stop+1):
        direct = traces["starter"][1][budget-traces["starter"][0]]
        cut = traces["edge"][1][budget-traces["edge"][0]]
        shared_mse = float(mean_squared_bias + mean_single_variance/budget)
        for baseline,risk in (("disjoint",direct),("shared",shared_mse)):
            # Certify the sign against roundoff from rational-to-double conversions.
            assert abs(cut-risk) > math.ulp(risk)+math.ulp(cut)
            better = "cut" if cut<risk else "direct"
            history = regimes[baseline]
            if not history or better != history[-1]["lower"]:
                history.append(dict(budget=budget, lower=better, direct_mse=risk,
                                    cut_mse=cut, gap=cut-risk))
    result["budget_sweep"] = dict(complete_range=[begin,stop],transitions=regimes["disjoint"],
                                  versus_shared_direct=regimes["shared"])
    print("oracle crossover",regimes,flush=True)
    output.mkdir(parents=True,exist_ok=True)
    write_json(output/"oracle.json",result)


def make_products(bundle, *, use_masks):
    products = []
    all_settings = []
    slices = {}
    for name, prepared in bundle.target_plans.items():
        start = len(all_settings)
        all_settings.extend(prepared.experiments)
        slices[name] = slice(start, len(all_settings))
        flat = sorted(i for _, ids in prepared.products for i in ids)
        assert flat == list(range(len(prepared.experiments)))
        for c, ids in prepared.products:
            active = [start + i for i in ids if not use_masks or prepared.experiments[i].parity_mask]
            products.append((c**2 / len(bundle.target_plans), active))
    return products, all_settings, slices


def run(output):
    validation = ROOT / "benchmark/results/validation"
    case_id = "validation-modular-direct-feasible-0"
    original = json.loads((validation / "cases" / (case_id + ".json")).read_text())
    case = next(c for c in load_suite(validation / "suite/manifest.json") if c.case_id == case_id)
    inputs = case.instance
    budget = inputs.base.shots
    output.mkdir(parents=True, exist_ok=True)
    report = dict(case_id=case_id, budget=budget, minimum=2, per_target_weight=1/len(inputs.targets),
                  exhaustive_checks=exhaustive_checks(), labels={}, plans={})
    methods = ["coefficient", "minimax", "mask_minimax"]
    for mode in ("starter", "edge"):
        rows = [row for row in original["rows"] if row["mode"] == mode]
        # Rebuild only the chosen strategies. The retrospective study is explicitly
        # conditional on the archived plan choices and performs no candidate search.
        choices = original["plans"][mode]["choices"]
        def fixed_plan(instance, allocation, *, limits):
            return plan(instance, choices[instance.metadata["target_name"]], allocation, limits=limits)
        with patch.object(participant, "build_plan", fixed_plan):
            bundle = plan_bundle(inputs, "participant")
        generic, settings, slices = make_products(bundle, use_masks=False)
        masked, _, _ = make_products(bundle, use_masks=True)
        report["plans"][mode] = dict(choices=choices, experiments=len(settings),
            zero_parity_masks=sum(e.parity_mask == 0 for e in settings),
            arity_counts={str(k):sum(len(ids)==k for _,ids in generic)
                          for k in sorted({len(ids) for _,ids in generic})})
        alternatives = dict(coefficient=[s.shots for s in settings],
            minimax=minimax_shots(generic, budget, n_experiments=len(settings)),
            mask_minimax=minimax_shots(masked, budget, n_experiments=len(settings)))
        assert {n:sum(alternatives["coefficient"][span]) for n,span in slices.items()} == original["plans"][mode]["target_shots"]
        measurements = {}
        for method in methods:
            counts = alternatives[method]
            key = tuple(counts)
            item = dict(shots_by_target={n:sum(counts[s]) for n,s in slices.items()},
                        counts_by_target={n:counts[s] for n,s in slices.items()},
                        worst_variance=worst_variance(generic, counts),
                        mask_worst_variance=worst_variance(masked, counts))
            label = f"{mode}/{method}"
            report["labels"][label] = item
            if method == "minimax":
                item["integer_optimality_certificate"] = certify_fixed_case(generic, counts)
            for s, n in zip(settings, counts, strict=True):
                s.shots = n
            for name, p in bundle.target_plans.items():
                target_counts = counts[slices[name]]
                p.metadata.update(allocated_target_shots=sum(target_counts),
                                  shot_allocation_min=min(target_counts), shot_allocation_max=max(target_counts))
            validate_bundle(inputs, bundle)
            if method == "coefficient":
                measurements[key] = [dict(seed=r["sampling_seed"], estimates={n:t["estimate"] for n,t in r["targets"].items()},
                                          squared_errors={n:t["squared_error"] for n,t in r["targets"].items()})
                                     for r in rows]
            elif key not in measurements:
                values = []
                for row in rows:
                    result = execute_bundle(inputs, bundle, seed=row["sampling_seed"])
                    assert result["physical_shots"] == budget and result["qiskit_reconstruction_agrees"]
                    estimates = {n: v["estimate"] for n,v in result["targets"].items()}
                    errors = {n:(v-row["targets"][n]["ideal_reference"])**2 for n,v in estimates.items()}
                    values.append(dict(seed=row["sampling_seed"], estimates=estimates, squared_errors=errors))
                measurements[key] = values
            item["repetitions"] = measurements[key]
            item["case_rmse"] = math.sqrt(mean(mean(r["squared_errors"].values()) for r in measurements[key]))
            print(label, item["shots_by_target"], item["worst_variance"], item["mask_worst_variance"], item["case_rmse"],flush=True)
    write_json(output / "allocations.json", {k:v["counts_by_target"] for k,v in report["labels"].items()})
    write_json(output / "report.json", report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=ROOT/"benchmark/results/allocation-analysis")
    parser.add_argument("--oracle",type=Path,metavar="MOMENTS_JSON",
                        help="run only the exact known-means allocation diagnostic")
    args = parser.parse_args()
    if args.oracle:
        run_oracle(args.oracle,args.output)
    else:
        run(args.output)
