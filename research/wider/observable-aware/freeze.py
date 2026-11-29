"""Fit the selector scales on development circuits, then freeze a fresh seed draw and the analysis."""
from pathlib import Path
from zipfile import ZipFile
import json

import numpy as np

import rate_selector
from evaluate import HERE, PROFILES, ROOT, WIDE, digest, dump

CODE = ["research/wider/observable-aware/evaluate.py", "research/wider/observable-aware/rate_selector.py",
        "python/wqcc_planner/lightcone.py", "python/wqcc_planner/pruning.py", "python/wqcc_planner/engine.py",
        "python/wqcc_planner/instances.py", "research/wider/native.py", "research/wider/pilot/paid_rule.py",
        "research/extension/c2_reuse.py", "benchmark/modular_moments.py"]
SIZES = {"6": 512, "8": 256}


def used_seeds():
    """Every circuit seed that appears in an archived design or result of this project."""
    found = set()

    def walk(value, inside):
        if isinstance(value, dict):
            for key, child in value.items():
                walk(child, inside or "seed" in str(key).lower())
        elif isinstance(value, list):
            for child in value:
                walk(child, inside)
        elif inside and isinstance(value, int) and not isinstance(value, bool):
            found.add(value)

    for folder in ("research", "benchmark", "results"):
        for path in (ROOT / folder).rglob("*.json"):
            if path.parent == HERE and path.name in ("design.json", "holdout.json", "summary.json"):
                continue
            try:
                walk(json.loads(path.read_text()), False)
            except (json.JSONDecodeError, UnicodeDecodeError):
                continue
    with ZipFile(WIDE / "garnet-review/garnet_mock_shots_and_replay.zip") as archive:
        found.update(row["seed"] for row in json.loads(archive.read("frozen_panel.json"))["rows"])
    return found


def design():
    development = json.loads((HERE / "development.json").read_text())["cases"]
    train = [row for row in development if row["profile"] == "reference-ring"]
    scales = {"calibrated": rate_selector.fit(train, "calibrated"), "blind": rate_selector.fit(train, "blind")}
    scales["stale"] = scales["calibrated"]
    prior = used_seeds()
    streams = np.random.SeedSequence(2026112908).spawn(len(SIZES))
    seeds = {}
    for (width, count), stream in zip(SIZES.items(), streams, strict=True):
        rng = np.random.default_rng(stream)
        batch = []
        while len(batch) < count:
            seed = int(rng.integers(1, 2**31))
            if seed not in prior:
                prior.add(seed)
                batch.append(seed)
        seeds[width] = batch
    return dict(
        question="Do structural folding and light-cone execution lower expected two-target risk on new circuits, "
                 "and can a rate-based selector choose between cutting and light-cone execution on a new device?",
        budget=12000, profiles=list(PROFILES), profile_parameters=PROFILES, seeds=seeds,
        sampling="NumPy SeedSequence(2026112908), one child stream per width; seeds uniform on [1, 2^31) without "
                 "replacement, excluding every circuit seed found in an archived design or result. No stopping rule.",
        generator="Original WQCC modular v2 template validation-modular-direct-feasible-0: one layer, weighted, "
                  "relabelled, disorder 0.4, module size width/2, max width equal to width.",
        metric="Expected two-target risk at 12,000 shots per policy: mean over endpoint ZZ and mean Z magnetization of "
               "squared bias plus sampling variance under the synthetic channels. No Monte Carlo sampling.",
        policies=dict(
            direct="One all-Z record of the full circuit shared by both targets.",
            joint="Incumbent default: graph-matched pair cut for the endpoint with pooled streams and the Jeffreys "
                  "ledger, magnetization from one joint record of the full circuit. Direct when the cut exceeds the cap.",
            pruned="Same cut and streams. Measurement-free streams are set to +1, cancelled monomials are removed and "
                   "the Jeffreys ledger is solved over the remaining streams. Same fallback.",
            cone_sites="Endpoint from its compact light-cone circuit; each magnetization site from its own light-cone "
                       "circuit, sites that see the same entangling gates sharing one circuit. Half the shots to the "
                       "endpoint, an equal share per site. Direct if no light cone removes an entangling gate.",
            cone_joint="Endpoint from its light-cone circuit, magnetization from one joint record of the full circuit, "
                       "half the shots each. Direct if the endpoint light cone removes no entangling gate.",
            cut_sites="Folded cut for the endpoint with site light cones for magnetization, one Jeffreys ledger. "
                      "Falls back to cone_sites when the cut exceeds the cap.",
            selector="Names one of direct, cone_joint, cone_sites, pruned, cut_sites: the lowest predicted risk from "
                     "four structural features per candidate, device error rates and the frozen scales below."),
        selector=dict(
            scales=scales,
            training="Scales are ratios of summed true components to summed features on the 144 reference-ring "
                     "development circuits (96 six-qubit, 48 eight-qubit seeds reused from the joint-readout study). "
                     "No low-noise-native or held-out-line outcome entered the fit.",
            modes=dict(calibrated="Device rates, each gate at its actual location.",
                       blind="Device rates with every location replaced by the device mean; own fitted scales.",
                       stale="Gate locations kept, magnitudes taken from another profile "
                             "(low-noise-native when the device is reference-ring, reference-ring otherwise).")),
        contrasts=[["pruned", "joint"], ["cone_sites", "direct"], ["cone_sites", "joint"], ["cut_sites", "joint"],
                   ["selector_calibrated", "direct"], ["selector_calibrated", "joint"],
                   ["selector_calibrated", "cone_sites"], ["selector_calibrated", "cut_sites"],
                   ["selector_calibrated", "selector_blind"], ["selector_calibrated", "selector_stale"]],
        inference="Paired differences over circuit seeds, every drawn circuit kept including fallbacks. Two-sided t "
                  "intervals at simultaneous 95% over all 60 contrast, profile and width combinations (Bonferroni). "
                  "A negative difference favours the first policy.",
        predictions="From development: pruned < joint, cone_sites < direct and cone_sites < joint in every cell; "
                    "cut_sites < joint in every cell; the selector within 5% of the better of cone_sites and cut_sites "
                    "in every cell; location information (blind) worth nothing; stale magnitudes cost risk.",
        decisions=dict(
            folding="Adopt as the allocation for cut plans only if the simultaneous upper bound of pruned minus joint "
                    "is below zero at both widths under reference-ring. Otherwise abandon.",
            light_cone="Adopt cone_sites over always-direct only if the upper bound of cone_sites minus direct is below "
                       "zero in all six cells. Otherwise abandon as a default.",
            incumbent="Replace joint as the default only if cone_sites or cut_sites has an upper bound below zero "
                      "against joint at both widths under reference-ring and joint is not significantly better in any cell.",
            selector="Abandon the selector if its mean risk exceeds the better of cone_sites and cut_sites by more than "
                     "5% of that policy's risk in any cell. Report calibration as valuable only where the interval of "
                     "calibrated minus blind or calibrated minus stale excludes zero."),
        development_sha256=digest(HERE / "development.json"),
        code_sha256={name: digest(ROOT / name) for name in CODE})


if __name__ == "__main__":
    out = HERE / "design.json"
    frozen = design()
    if out.exists() and json.loads(out.read_text()) != json.loads(json.dumps(frozen)):
        raise ValueError("A different frozen design is already present")
    dump(out, frozen)
    print({width: len(batch) for width, batch in frozen["seeds"].items()}, digest(out))
