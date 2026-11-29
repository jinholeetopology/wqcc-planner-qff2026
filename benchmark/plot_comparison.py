"""Render the validation scores and the changed case from the saved benchmark records."""
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    results = Path(__file__).resolve().parent / "results" / "validation"
    scores = json.loads((results / "scores.json").read_text())["methods"]
    case = json.loads((results / "cases" / "validation-modular-direct-feasible-0.json").read_text())
    errors = {row["mode"]: row["macro_rmse"] for row in scores}
    rules = ["starter", "workbook_average", "calibrated_mean", "edge"]
    names = ["Direct-first starter", "Workbook nominal rate", "Topology-wide mean", "Per-edge rate"]
    fig, (accuracy, allocation) = plt.subplots(1, 2, figsize=(10.5, 3.5), layout="constrained")
    bars = accuracy.barh(names, [errors[rule] for rule in rules],
                         color=["#6c7d8e", "#6c7d8e", "#6c7d8e", "#16685c"])
    accuracy.bar_label(bars, fmt="%.4f", padding=4, fontsize=9)
    accuracy.invert_yaxis()
    accuracy.set(xlim=(0, 0.073), xlabel="Macro RMSE  (lower is better)",
                 title="Six-qubit validation · 10 cases")

    modes = ["starter", "edge"]
    primary = [case["plans"][mode]["target_shots"]["primary"] for mode in modes]
    magnet = [case["plans"][mode]["target_shots"]["magnetization_z"] for mode in modes]
    allocation.barh([0, 1], primary, color="#24558a", label="Endpoint correlation")
    allocation.barh([0, 1], magnet, left=primary, color="#e9a53b", label="Mean magnetization")
    for i, (left, right) in enumerate(zip(primary, magnet)):
        allocation.text(left / 2, i, f"{left:,}", color="white", ha="center", va="center")
        if right > 1000:
            allocation.text(left + right / 2, i, f"{right:,}", ha="center", va="center")
        else:
            allocation.annotate(f"{right:,}", (left + right / 2, i), xytext=(7, 0),
                                textcoords="offset points", va="center", fontsize=9)
    allocation.set(yticks=[0, 1], yticklabels=["Direct-first", "Per-edge"],
                   xlabel="Shots per request", xlim=(0, 13500), xticks=[0, 4000, 8000, 12000],
                   title="Shared budget · modular counterexample")
    allocation.invert_yaxis()
    allocation.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=2,
                      frameon=False, fontsize=8)
    for axis in (accuracy, allocation):
        axis.spines[["right", "top"]].set_visible(False)
        axis.set_axisbelow(True)
        axis.grid(axis="x", alpha=0.18)
    fig.savefig(results / "comparison.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()
