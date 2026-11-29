"""Paired, all-draw contrasts for the frozen design, and the decisions it fixed in advance."""
from argparse import ArgumentParser
from collections import Counter
from math import sqrt
from pathlib import Path
from statistics import mean
import json

import numpy as np
from scipy.stats import t

import rate_selector

HERE = Path(__file__).resolve().parent
FIXED = ("direct", "joint", "pruned", "cone_joint", "cone_sites", "cut_sites")


def contrast(differences, alpha):
    values = np.asarray(differences, float)
    count = len(values)
    centre, error = float(values.mean()), float(values.std(ddof=1) / sqrt(count))
    half = float(t.ppf(1 - alpha / 2, count - 1)) * error
    return dict(gap=centre, se=error, simultaneous=[centre - half, centre + half],
                lower=int(np.sum(values < -1e-12)), tie=int(np.sum(np.abs(values) <= 1e-12)),
                higher=int(np.sum(values > 1e-12)))


def main():
    parser = ArgumentParser()
    parser.add_argument("--design", type=Path, default=HERE / "design.json")
    parser.add_argument("--results", type=Path, default=HERE / "holdout.json")
    parser.add_argument("--output", type=Path, default=HERE / "summary.json")
    args = parser.parse_args()
    design = json.loads(args.design.read_text())
    document = json.loads(args.results.read_text())
    rows = document["cases"]
    failures = [row for row in rows if "error" in row]
    if failures:
        raise SystemExit(f"{len(failures)} circuits failed a check, e.g. {failures[0]}")
    scales = design["selector"]["scales"]
    for row in rows:
        for mode in rate_selector.MODES:
            choice = rate_selector.choose(row, scales[mode], mode)
            row[f"choice_{mode}"], row[f"selector_{mode}"] = choice, row[choice]
        row["hindsight"] = min(row[name] for name in row["available"])
    widths = sorted({row["width"] for row in rows})
    alpha = 0.05 / (len(design["contrasts"]) * len(design["profiles"]) * len(widths))
    cells = {}
    for profile in design["profiles"]:
        for width in widths:
            group = [row for row in rows if row["profile"] == profile and row["width"] == width]
            assert len(group) == len(design["seeds"][str(width)])
            names = FIXED + tuple(f"selector_{mode}" for mode in rate_selector.MODES) + ("hindsight",)
            means = {name: mean(row[name] for row in group) for name in names}
            better = min(("cone_sites", "cut_sites"), key=means.get)
            cuts = [row["cut"] for row in group if row["feasible"]]
            cells[f"{profile}/{width}"] = dict(
                circuits=len(group), cut_feasible=len(cuts),
                endpoint_cone_shrinks=sum(row["cone"]["applies"] for row in group),
                site_cones_shrink=sum(row["cone"]["site_cones_shrink"] for row in group),
                mean_risk=means,
                relative_to_direct_pct={name: 100 * (value / means["direct"] - 1) for name, value in means.items()},
                contrasts={f"{a} - {b}": contrast([row[a] - row[b] for row in group], alpha)
                           for a, b in design["contrasts"]},
                choices={mode: dict(Counter(row[f"choice_{mode}"] for row in group)) for mode in rate_selector.MODES},
                better_fixed=better,
                selector_excess_over_better_fixed_pct=100 * (means["selector_calibrated"] / means[better] - 1),
                selector_regret_to_hindsight_pct=100 * (means["selector_calibrated"] / means["hindsight"] - 1),
                mechanism=dict(
                    shots_on_measurement_free_pct=100 * mean(c["shots_on_constant"] for c in cuts) / design["budget"] if cuts else None,
                    shots_on_cancelled_pct=100 * mean(c["shots_on_cancelled"] for c in cuts) / design["budget"] if cuts else None,
                    mean_abs_endpoint_bias=dict(
                        direct=mean(sqrt(row["components"]["direct"][0]) for row in group),
                        cone=mean(abs(row["cone"]["endpoint_bias"]) for row in group),
                        cut=mean(abs(c["endpoint_bias"]) for c in cuts) if cuts else None),
                    mean_abs_magnetization_bias=dict(
                        full_circuit=mean(abs(row["cone"]["magnetization_bias"][0]) for row in group),
                        site_cones=mean(abs(row["cone"]["magnetization_bias"][1]) for row in group))))
    upper = lambda cell, name: cells[cell]["contrasts"][name]["simultaneous"][1]
    lower = lambda cell, name: cells[cell]["contrasts"][name]["simultaneous"][0]
    reference = [f"reference-ring/{width}" for width in widths]
    replaced = [name for name in ("cone_sites - joint", "cut_sites - joint")
                if all(upper(cell, name) < 0 for cell in reference) and all(lower(cell, name) <= 0 for cell in cells)]
    decisions = dict(
        folding_adopted=all(upper(cell, "pruned - joint") < 0 for cell in reference),
        light_cone_adopted=all(upper(cell, "cone_sites - direct") < 0 for cell in cells),
        incumbent_replaced_by=replaced,
        selector_kept=all(cell["selector_excess_over_better_fixed_pct"] <= 5 for cell in cells.values()),
        location_information_helps_in=[name for name in cells if upper(name, "selector_calibrated - selector_blind") < 0],
        current_magnitudes_help_in=[name for name in cells if upper(name, "selector_calibrated - selector_stale") < 0])
    summary = dict(design_sha256=document["design_sha256"], simultaneous_alpha_each=alpha, cells=cells, decisions=decisions)
    args.output.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    scale = 1e6
    for name, cell in cells.items():
        print(f"\n{name}: {cell['circuits']} circuits, cut feasible {cell['cut_feasible']}")
        print("   mean risk x1e-6:", {k: round(v * scale, 1) for k, v in cell["mean_risk"].items()})
        for label, c in cell["contrasts"].items():
            print(f"   {label:42} {c['gap']*scale:+9.1f}  [{c['simultaneous'][0]*scale:+9.1f}, {c['simultaneous'][1]*scale:+9.1f}]"
                  f"  lower/tie/higher {c['lower']}/{c['tie']}/{c['higher']}")
        print("   selector picks:", cell["choices"]["calibrated"], f"| vs better fixed ({cell['better_fixed']}): "
              f"{cell['selector_excess_over_better_fixed_pct']:+.1f}% | regret to hindsight {cell['selector_regret_to_hindsight_pct']:+.1f}%")
    print("\ndecisions:", json.dumps(decisions, indent=1))


if __name__ == "__main__":
    main()
