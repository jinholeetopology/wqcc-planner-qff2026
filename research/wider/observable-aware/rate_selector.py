"""A rate-based choice among complete policies, with eight scale factors learned offline.

``evaluate.py`` stores, for each candidate policy, four data-free features:
prior-averaged endpoint bias and variance, and the same for magnetization.
Training turns each feature into a prediction by one multiplicative scale per
kind of estimate. The selector then names the candidate with the lowest
predicted two-target risk. Ideal values are used for these training labels
only; choosing a policy for a new circuit needs the features and the scales.
"""
from math import fsum

KINDS = {"direct": ("single", "joint"), "cone_joint": ("single", "joint"), "cone_sites": ("single", "sites"),
         "pruned": ("cut", "joint"), "cut_sites": ("cut", "sites")}
MODES = ("calibrated", "blind", "stale")
UNIT = {"endpoint": {"single": [1.0, 1.0], "cut": [1.0, 1.0]},
        "magnetization": {"joint": [1.0, 1.0], "sites": [1.0, 1.0]}}


def fit(rows, mode="calibrated"):
    """Ratio of summed true components to summed features, per kind of estimate."""
    totals = {"endpoint": {"single": [[], [], [], []], "cut": [[], [], [], []]},
              "magnetization": {"joint": [[], [], [], []], "sites": [[], [], [], []]}}
    for row in rows:
        for name in row["available"]:
            true, feature = row["components"][name], row["features"][mode][name]
            endpoint, magnetization = KINDS[name]
            for offset, (target, kind) in enumerate((("endpoint", endpoint), ("magnetization", magnetization))):
                for part in (0, 1):
                    totals[target][kind][2 * part].append(true[2 * offset + part])
                    totals[target][kind][2 * part + 1].append(feature[2 * offset + part])
    return {target: {kind: [fsum(v[0]) / fsum(v[1]), fsum(v[2]) / fsum(v[3])] for kind, v in kinds.items()}
            for target, kinds in totals.items()}


def predict(row, scales, mode):
    """Predicted two-target risk of every candidate available for this circuit."""
    out = {}
    for name in row["available"]:
        feature = row["features"][mode][name]
        endpoint, magnetization = KINDS[name]
        e, m = scales["endpoint"][endpoint], scales["magnetization"][magnetization]
        out[name] = (e[0] * feature[0] + e[1] * feature[1] + m[0] * feature[2] + m[1] * feature[3]) / 2
    return out


def choose(row, scales, mode):
    predicted = predict(row, scales, mode)
    return min(predicted, key=predicted.get)


def realised(row, scales, mode):
    """True risk of the policy the selector names."""
    return row[choose(row, scales, mode)]
