"""Expected two-target risk of structural folding, light-cone execution and a rate-based selector.

Everything a policy decides (circuits, shot ledgers, fallbacks, selector
features) is computed from the circuit, the targets and the device description.
Ideal and noisy expectations enter afterwards, and only to score those decisions.
"""
from argparse import ArgumentParser
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from copy import deepcopy
from hashlib import sha256
from math import fsum, prod
from pathlib import Path
import json
import sys

import numpy as np
from qiskit import QuantumCircuit
from qiskit.quantum_info import SparsePauliOp, Statevector

HERE = Path(__file__).resolve().parent
WIDE = HERE.parent
ROOT = WIDE.parent.parent
sys.path.insert(0, str(WIDE / "pilot"))
from paid_rule import get_template, native
from c2_reuse import LedgerObjective, Population
from wqcc_planner import lightcone, pruning
from wqcc_planner.instances import HardwareProfile

PROFILES = {
    # The device of every earlier simulator study in this project.
    "reference-ring": None,
    # Lower error rates and no routing: a stand-in for a natively embedded device.
    "low-noise-native": dict(name="synthetic-low-noise-native", topology="all_to_all",
                             one_qubit_error=0.0003, two_qubit_error=0.005, readout_error=0.008),
    # Written down before any policy was run on it, and never used in development.
    "held-out-line": dict(name="synthetic-held-out-line", topology="line",
                          one_qubit_error=0.0005, two_qubit_error=0.009, readout_error=0.012),
}
# Magnitudes a planner would hold if its calibration were out of date.
STALE = {"reference-ring": "low-noise-native", "low-noise-native": "reference-ring",
         "held-out-line": "reference-ring"}
# Complete policies the selector may name, with the kind of endpoint and magnetization estimate each uses.
CANDIDATES = {"direct": ("single", "joint"), "cone_joint": ("single", "joint"), "cone_sites": ("single", "sites"),
              "pruned": ("cut", "joint"), "cut_sites": ("cut", "sites")}
MODES = ("calibrated", "blind", "stale")


def dump(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def hardware(profile):
    return HardwareProfile(**(PROFILES[profile] or get_template()["kwargs"]["hardware"]))


def build(width, seed, budget, profile):
    """Same construction as pilot/paid_rule.build_inputs, with an optional device override."""
    spec = deepcopy(get_template())
    spec["kwargs"].update(seed=seed, n_qubits=width, max_width=width, module_size=width // 2)
    if PROFILES[profile] is not None:
        spec["kwargs"]["hardware"] = dict(PROFILES[profile])
    req = native.case_from_spec(spec, shots=budget).instance
    _, matched, edges = native.layout_summaries(req)
    crossing = sum(edges.values()) - sum(edges[p] for p in matched)
    measured = req.base.circuit.copy()
    measured.measure_all()
    compiled, = native.engine._compile([measured], req.base)
    targets = [native.z_terms(req.targets[name]) for name in native.NAMES]
    assert len(targets[0]) == 1 and targets[0][0][0] == 1.0 and targets[0][0][1].bit_count() == 2
    try:
        streams, polys, full, _ = native.design_cut(req, matched)
        cut = streams, polys, full
    except native.engine.InfeasiblePlan:
        cut = None
    return req, compiled, targets, int(compiled.count_ops().get("cx", 0)), crossing, cut


def degree(polys):
    return max(max(Counter(word).values(), default=0) for terms in polys for _, word in terms)


def site_label(width, qubit):
    return "".join("Z" if width - 1 - position == qubit else "I" for position in range(width))


def cone_circuit(circuit, kept, support):
    """Sub-circuit of the kept instructions on just the qubits it uses, every qubit measured."""
    touched = {circuit.find_bit(q).index for index in kept for q in circuit.data[index].qubits}
    qubits = sorted(touched | set(support))
    position = {qubit: index for index, qubit in enumerate(qubits)}
    compact = QuantumCircuit(len(qubits))
    for index in sorted(kept):
        instruction = circuit.data[index]
        compact.append(instruction.operation, [position[circuit.find_bit(q).index] for q in instruction.qubits])
    compact.measure_all()
    return compact, position


def light_cone_plan(req, budget):
    """Compact light-cone circuits for the endpoint and for each magnetization site.

    Sites that see the same entangling gates share one circuit (the union of
    their kept instructions, which is still exact for each of them) and are read
    from the same shots. Shots follow the symmetric Jeffreys design used by the
    cut policy: half to the endpoint stream and an equal share to each site.
    """
    circuit, width = req.base.circuit, req.base.circuit.num_qubits
    primary = req.targets["primary"]
    label, = [text for text, _ in primary.to_list()]
    endpoint_qubits = [q for q, letter in enumerate(reversed(label)) if letter != "I"]
    cone = lightcone.light_cone(circuit, primary)
    design = [[(0.0, ()), (1.0, (0,))], [(0.0, ())] + [(1 / width, (1 + q,)) for q in range(width)]]
    ledger, _ = LedgerObjective.symmetric_prior(design, width + 1).solve(budget, floor=2)
    plan = dict(cone=cone, applies=cone.removes_entangling_gate, endpoint_shots=int(ledger[0]),
                site_shots=[int(n) for n in ledger[1:]])
    compact, position = cone_circuit(circuit, cone.kept, endpoint_qubits)
    pending = [compact]
    plan["endpoint"] = dict(mask=sum(1 << position[q] for q in endpoint_qubits))
    groups = {}
    for site in range(width):
        site_cone = lightcone.light_cone(circuit, SparsePauliOp(site_label(width, site)))
        entangling = tuple(i for i in site_cone.kept if len(circuit.data[i].qubits) > 1)
        group = groups.setdefault(entangling, dict(sites=[], kept=set()))
        group["sites"].append(site)
        group["kept"].update(site_cone.kept)
    plan["sites"] = []
    for group in groups.values():
        compact, position = cone_circuit(circuit, group["kept"], group["sites"])
        pending.append(compact)
        plan["sites"].append(dict(sites=group["sites"], bits=[position[q] for q in group["sites"]],
                                  entangling=sum(1 for i in group["kept"] if len(circuit.data[i].qubits) > 1)))
    compiled = native.engine._compile(pending, req.base)
    for target, physical in zip([plan["endpoint"], *plan["sites"]], compiled, strict=True):
        target["circuit"] = physical
    plan["site_cones_shrink"] = any(g["entangling"] < cone.multi_qubit_gates for g in plan["sites"])
    return plan


def cut_plan(cut, width, budget):
    """Fold the pooled cut, then solve one Jeffreys ledger per way of reading magnetization."""
    streams, polys, full = cut
    terms = [(c, word) for c, word in polys[1] if c]
    assert len(terms) == width and all(len(word) == 1 and abs(c - 1 / width) < 1e-13 for c, word in terms)
    mag = [word[0] for _, word in terms]
    folded = pruning.simplify(streams, polys)
    compact, live = folded.compact()
    position = {stream: index for index, stream in enumerate(live)}
    assert all(stream in position for stream in mag)
    pruned, _ = LedgerObjective.symmetric_prior(compact, len(live)).solve(budget, floor=max(2, degree(compact)))
    # endpoint polynomial on its own stream numbering, for both ledgers
    endpoint = sorted({s for _, word in folded.targets[0] for s in word})
    local = {stream: index for index, stream in enumerate(endpoint)}
    poly = [(c, tuple(local[s] for s in word)) for c, word in folded.targets[0]]
    mixed = [poly, [(0.0, ())] + [(1 / width, (len(endpoint) + q,)) for q in range(width)]]
    mixed_ledger, _ = LedgerObjective.symmetric_prior(mixed, len(endpoint) + width).solve(
        budget, floor=max(2, degree(mixed)))
    return dict(streams=streams, polys=polys, full=full, mag=mag, folded=folded, compact=compact, live=live,
                position=position, pruned=pruned, endpoint=endpoint, poly=poly,
                pruned_endpoint_shots=[int(pruned[position[s]]) for s in endpoint],
                pruned_magnetization=int(sum(pruned[position[s]] for s in mag)),
                mixed_endpoint_shots=[int(n) for n in mixed_ledger[:len(endpoint)]],
                mixed_site_shots=[int(n) for n in mixed_ledger[len(endpoint):]])


def rate_table(device, other, width, mode):
    """Per-qubit and per-link error rates a planner can read from the device description.

    ``calibrated`` uses the device's own rates and where each gate sits.
    ``blind`` keeps the device's rates but replaces every location by the device mean.
    ``stale`` keeps locations but takes the magnitudes from a different calibration.
    """
    source = other if mode == "stale" else device
    one = [source.one_qubit_error * (1 + 0.1 * q) for q in range(width)]
    read = [source.readout_error * (1 + 0.1 * q) for q in range(width)]
    two = {tuple(sorted((a, b))): source.two_qubit_error * (1 + 0.1 * (a + b)) for a, b in device.edges(width)}
    if mode == "blind":
        one, read = [fsum(one) / width] * width, [fsum(read) / width] * width
        two = dict.fromkeys(two, fsum(two.values()) / len(two))
    return one, read, two


def survival(circuit, mask, table):
    """Product of gate and readout survival factors: a crude attenuation of the measured parity."""
    one, read, two = table
    value, measured = 1.0, {}
    for instruction in circuit.data:
        name = instruction.operation.name
        qubits = [circuit.find_bit(q).index for q in instruction.qubits]
        if name == "cx":
            value *= 1 - two[tuple(sorted(qubits))]
        elif name in ("sx", "x"):
            value *= 1 - one[qubits[0]]
        elif name == "measure":
            measured[circuit.find_bit(instruction.clbits[0]).index] = qubits[0]
    for bit, qubit in measured.items():
        if mask >> bit & 1:
            value *= 1 - 2 * read[qubit]
    return value


def selector_features(table, width, budget, compiled, endpoint_mask, cones, cuts):
    """[endpoint bias, endpoint variance, magnetization bias, magnetization variance] per candidate.

    These are prior averages under the Jeffreys design prior (parity means with
    second moment 1/2): a parity with survival S gets squared bias (1 - S)^2 / 2
    and one-shot variance 1/2. They are features, not calibrated predictions.
    """
    def single(circuit, mask, shots):
        return [(1 - survival(circuit, mask, table)) ** 2 / 2, 0.5 / shots]

    def joint(shots):
        return [fsum((1 - survival(compiled, 1 << q, table)) ** 2 / 2 for q in range(width)) / width ** 2,
                0.5 / width / shots]

    def sites(shots_by_site):
        bias = variance = 0.0
        for group in cones["sites"]:
            bias += fsum((1 - survival(group["circuit"], 1 << bit, table)) ** 2 / 2 for bit in group["bits"]) / width ** 2
            variance += 0.5 * len(group["sites"]) / width ** 2 / sum(shots_by_site[q] for q in group["sites"])
        return [bias, variance]

    def cut(shots):
        factor = [survival(cuts["streams"][s].circuit, cuts["streams"][s].parity_mask, table) for s in cuts["endpoint"]]
        bias = fsum(c * c * (prod(factor[s] for s in word) - 1) ** 2 / 2 ** len(word) for c, word in cuts["poly"] if word)
        objective = LedgerObjective.symmetric_prior([cuts["poly"]], len(cuts["endpoint"]))
        return [bias, objective.value_gradient(np.asarray(shots, float))[0]]

    cone_endpoint = single(cones["endpoint"]["circuit"], cones["endpoint"]["mask"], cones["endpoint_shots"])
    features = dict(direct=single(compiled, endpoint_mask, budget) + joint(budget))
    if cones["applies"]:
        features["cone_joint"] = cone_endpoint + joint(budget - cones["endpoint_shots"])
    if cones["applies"] or cones["site_cones_shrink"]:
        features["cone_sites"] = cone_endpoint + sites(cones["site_shots"])
    if cuts:
        features["pruned"] = cut(cuts["pruned_endpoint_shots"]) + joint(cuts["pruned_magnetization"])
        features["cut_sites"] = cut(cuts["mixed_endpoint_shots"]) + sites(cuts["mixed_site_shots"])
    return features


def score(job):
    width, seed, budget, profile = job
    req, compiled, targets, cx, crossing, cut = build(width, seed, budget, profile)
    # ---- planning: nothing below this line and above "scoring" sees an expectation value ----
    cuts = cut_plan(cut, width, budget) if cut else None
    cones = light_cone_plan(req, budget)
    stale = hardware(STALE[profile])
    features = {mode: selector_features(rate_table(req.base.hardware, stale, width, mode), width, budget,
                                        compiled, targets[0][0][1], cones, cuts) for mode in MODES}
    # ---- scoring ------------------------------------------------------------------------------
    noisy = native.Evaluator(req.base.hardware, width)
    clean = native.Evaluator(native.IDEAL, width)
    state = Statevector.from_instruction(req.base.circuit)
    ideal = np.array([state.expectation_value(req.targets[name]).real for name in native.NAMES])
    d = native.shared_direct(req, ideal, noisy, clean)
    mag_one = budget * d["variance"][1]
    mag_bias2 = d["bias"][1] ** 2
    components = dict(direct=[d["bias"][0] ** 2, d["variance"][0], mag_bias2, d["variance"][1]])
    # endpoint on its own light cone
    n_end = cones["endpoint_shots"]
    assert abs(clean.terminal(cones["endpoint"]["circuit"])(cones["endpoint"]["mask"]) - ideal[0]) < 1e-10
    end_mean = noisy.terminal(cones["endpoint"]["circuit"])(cones["endpoint"]["mask"])
    cone_endpoint = [(end_mean - ideal[0]) ** 2, (1 - end_mean ** 2) / n_end]
    # magnetization from per-site light cones; sites of one circuit are read jointly
    site_mean, group_one = np.zeros(width), []
    for group in cones["sites"]:
        exact, moment = clean.terminal(group["circuit"]), noisy.terminal(group["circuit"])
        for site, bit in zip(group["sites"], group["bits"]):
            reference = state.expectation_value(SparsePauliOp(site_label(width, site))).real
            assert abs(exact(1 << bit) - reference) < 1e-10
            site_mean[site] = moment(1 << bit)
        second = fsum(moment((1 << a) ^ (1 << b)) for a in group["bits"] for b in group["bits"])
        first = fsum(moment(1 << a) for a in group["bits"])
        group_one.append((second - first ** 2) / width ** 2)  # one-shot variance of this circuit's share

    def site_variance(shots_by_site):
        return fsum(one / sum(shots_by_site[q] for q in group["sites"]) for one, group in zip(group_one, cones["sites"]))

    sites_bias2 = (site_mean.mean() - ideal[1]) ** 2
    if cones["applies"]:
        components["cone_joint"] = cone_endpoint + [mag_bias2, mag_one / (budget - n_end)]
    if cones["applies"] or cones["site_cones_shrink"]:
        components["cone_sites"] = cone_endpoint + [sites_bias2, site_variance(cones["site_shots"])]
    record = dict(width=width, seed=seed, profile=profile, cx=cx, crossing=crossing, ideal=ideal.tolist(),
                  feasible=cut is not None,
                  cone=dict(cones["cone"].summary(), applies=cones["applies"],
                            site_groups=[[g["sites"], g["entangling"]] for g in cones["sites"]],
                            site_cones_shrink=cones["site_cones_shrink"],
                            endpoint_cx=int(cones["endpoint"]["circuit"].count_ops().get("cx", 0)),
                            endpoint_bias=float(end_mean - ideal[0]),
                            magnetization_bias=[float(d["bias"][1]), float(site_mean.mean() - ideal[1])]))
    if cuts:
        streams, polys, full, folded = cuts["streams"], cuts["polys"], cuts["full"], cuts["folded"]
        compact, live, position, mag = cuts["compact"], cuts["live"], cuts["position"], cuts["mag"]
        mu = np.array([noisy.expectation(s) for s in streams])
        assert all(abs(mu[s] - 1) < 1e-12 for s in folded.constant)
        mean = np.array([fsum(c * prod(mu[i] for i in word) for c, word in terms) for terms in polys])
        mu_live = mu[live]
        folded_mean = np.array([fsum(c * prod(mu_live[i] for i in word) for c, word in terms) for terms in compact])
        assert np.allclose(folded_mean, mean, rtol=0, atol=1e-12)
        endpoint_bias2 = (mean[0] - ideal[0]) ** 2
        # incumbent: unfolded ledger, joint magnetization record
        var = np.diag(Population(polys, mu).covariance(full))
        mag_full = int(sum(full[mag]))
        components["joint"] = [endpoint_bias2, var[0], mag_bias2, mag_one / mag_full]
        # folded recipe, ledger over live streams only
        population = Population(compact, mu_live)
        var_p = np.diag(population.covariance(cuts["pruned"]))
        components["pruned"] = [endpoint_bias2, var_p[0], mag_bias2, mag_one / cuts["pruned_magnetization"]]
        # hindsight only: the ledger a planner could reach if it knew every stream mean
        known, _ = LedgerObjective(compact, mu_live, np.zeros(len(live))).solve(budget, floor=max(2, degree(compact)))
        var_k = np.diag(population.covariance(known))
        mag_k = int(sum(known[position[s]] for s in mag))
        components["pruned_known_means"] = [endpoint_bias2, var_k[0], mag_bias2, mag_one / mag_k]
        # folded cut endpoint with site-cone magnetization
        var_mixed = Population([cuts["poly"]], mu[cuts["endpoint"]]).covariance(
            np.asarray(cuts["mixed_endpoint_shots"]))[0, 0]
        components["cut_sites"] = [endpoint_bias2, var_mixed, sites_bias2, site_variance(cuts["mixed_site_shots"])]
        record["cut"] = dict(streams=len(streams), constant=len(folded.constant), cancelled=len(folded.dead),
                             live=len(live), recipes=len(polys[0]) - 1,
                             recipes_folded=sum(1 for _, word in folded.targets[0] if word),
                             shots_on_constant=int(sum(full[list(folded.constant)])),
                             shots_on_cancelled=int(sum(full[list(folded.dead)])),
                             endpoint_bias=float(mean[0] - ideal[0]),
                             magnetization_shots=[mag_full, cuts["pruned_magnetization"], mag_k])
    components = {name: [float(x) for x in values] for name, values in components.items()}
    risk = {name: fsum(values) / 2 for name, values in components.items()}
    assert abs(risk["direct"] - d["mse"]) < 1e-12
    # every policy keeps its declared fallback, so all circuits stay in every mean
    fallback = dict(joint="direct", pruned="direct", pruned_known_means="direct", cone_joint="direct",
                    cone_sites="direct", cut_sites="cone_sites")
    for name in ("joint", "pruned", "pruned_known_means", "cone_joint", "cone_sites", "cut_sites"):
        record[name] = risk.get(name, risk.get(fallback[name], risk["direct"]))
    record.update(direct=risk["direct"], components=components,
                  available=[name for name in CANDIDATES if name in components],
                  features={mode: {name: [float(x) for x in values] for name, values in table.items()}
                            for mode, table in features.items()})
    assert all(set(features[mode]) == set(record["available"]) for mode in MODES)
    return record


def safe_score(job):
    """A failed check on one circuit is recorded, not allowed to discard the other results."""
    try:
        return score(job)
    except Exception as error:  # reported by analyze.py; any entry invalidates the summary
        width, seed, _, profile = job
        return dict(width=width, seed=seed, profile=profile, error=f"{type(error).__name__}: {error}")


def main():
    parser = ArgumentParser()
    parser.add_argument("--design", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    design = json.loads(args.design.read_text())
    for name, expected in design.get("code_sha256", {}).items():
        assert digest(ROOT / name) == expected, f"{name} changed after the design was frozen"
    if args.output.exists():
        raise FileExistsError("refusing to overwrite an existing result file")
    jobs = [(int(width), seed, design["budget"], profile)
            for profile in design["profiles"] for width, seeds in design["seeds"].items() for seed in seeds]
    results = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for count, row in enumerate(pool.map(safe_score, jobs, chunksize=2), 1):
            results.append(row)
            if count % 128 == 0:
                print(count, "/", len(jobs), flush=True)
    dump(args.output, dict(design_sha256=digest(args.design), cases=results))


if __name__ == "__main__":
    main()
