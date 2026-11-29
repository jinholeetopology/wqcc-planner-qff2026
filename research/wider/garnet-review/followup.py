"""Analyze the supplied Garnet fixture offline with the existing project interpreter."""
from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE / "garnet_mock_shots_and_replay.zip"


def conditional_saving(signs, sizes):
    """Two-target risk saved by using every bit, conditional on the joint records."""
    counts = np.asarray(sizes)
    n, width = signs.shape
    if len(counts) != width or min(counts) < 1 or n != counts.sum() or n < 2:
        raise ValueError("Incompatible thinning allocation")
    cov = np.cov(signs, rowvar=False, ddof=1)
    return float((sum(cov.diagonal() / counts) - cov.sum() / n) / (2 * width**2))


def bootstrap(rows, width):
    subset = [r for r in rows if r["width"] == width]
    increments = np.array([(r["thinned"] - r["joint"], r["separate"] - r["joint"]) for r in subset])
    rng = np.random.default_rng(20261129 + width)
    draws = []
    for start in range(0, 19999, 128):
        picks = rng.integers(len(subset), size=(min(128, 19999-start), len(subset)))
        totals = increments[picks].sum(axis=1)
        if np.any(totals[:, 1] <= 0):
            raise ArithmeticError("Inspect the ratio distribution near zero")
        draws.extend(100 * totals[:, 0] / totals[:, 1])
    num, denom = increments.sum(axis=0)
    return dict(share=100*num/denom, percentile95=np.quantile(draws, [.025,.975]).tolist())


def score_fixture(archive, panel, decoded):
    by_seed = {r["seed"]: r for r in panel}
    records = []
    grouped = defaultdict(dict)
    for entry in json.loads(archive.read("index.json"))["runs"]:
        sc = entry["schedule"]
        row = by_seed[sc["seed"]]
        m = decoded[sc["run_id"]]["m"]
        ref = row["ideal"][1]
        sizes = [s["shots"] for s in sorted(row["sites"], key=lambda s:s["wire"])]
        batch_variances = []
        budget = 0
        for batch in entry["artifacts"]:
            budget += batch["shots"] * len(batch["circuits"])
            if not any(k=="j" or k.startswith("z") for k in batch["circuits"]):
                continue
            raw = archive.read(batch["path"])
            assert sha256(raw).hexdigest() == batch["sha256"]
            for name, result in zip(batch["circuits"],json.loads(raw), strict=True):
                if name=="j":
                    last = row["full_program"][-1]
                    cols = [last["locus"].index(q) for q in row["wires"]]
                    signs = 1-2*np.asarray(result[last["args"]["key"]])[:,cols]
                    assert signs.shape == (sum(sizes), row["width"]) and abs(signs.mean()-m)<1e-12
                    v = signs.mean(axis=1).var(ddof=1)/len(signs)
                    batch_variances.append(v)
                    saved = conditional_saving(signs,sizes)
                    assert saved >= -1e-14
                    thin = decoded[sc["run_id"]]["thin_m"]
                    records.append(dict(**sc, conditional_saving=saved,
                                        realized_saving=((thin-ref)**2-(m-ref)**2)/2))
                elif name.startswith("z"):
                    values, = result.values()
                    signs = 1-2*np.array(values).ravel()
                    assert len(signs)==batch["shots"]
                    batch_variances.append(signs.var(ddof=1)/(len(signs)*row["width"]**2))
        assert budget == 12000
        assert len(batch_variances)==(1 if sc["policy"]=="J" else row["width"])
        grouped[sc["seed"],sc["block"],sc["rep"]][sc["policy"]] = (m,sum(batch_variances))

    deltas = defaultdict(list)
    for (seed,block,_), pair in grouped.items():
        ref = by_seed[seed]["ideal"][1]
        (j,vj),(s,vs) = pair["J"],pair["S"]
        gap = (j-ref)**2-(s-ref)**2
        deltas[seed,block].append([j-s, gap, vj-vs, gap-(vj-vs)])
    by_block = [dict(seed=k[0],block=k[1],pairs=len(v),**dict(zip(
        ("mean_shift","mag_loss_gap","within_shot_variance_gap","debiased_squared_bias_gap"),
        np.mean(v,axis=0)))) for k,v in deltas.items()]
    return records, sorted(by_block,key=lambda r:(r["seed"],r["block"]))


def public_results():
    control = json.loads((HERE.parent / "review3-control/results.json").read_text())["cases"]
    holdout = json.loads((HERE.parent / "joint-confirmation/holdout.json").read_text())["cases"]
    schedule = json.loads((HERE.parent / "review3/iqm-schedule.json").read_text())
    by_seed = {r["seed"]: r for r in holdout}
    fields = ("seed", "width", "direct", "joint", "separate", "ideal")
    baselines = [{k: by_seed[case["seed"]][k] for k in fields} for case in schedule["cases"]]
    return dict(bootstrap={str(w): bootstrap(control, w) for w in (6, 8)},
                simulator_baselines=baselines)


def main():
    parser = ArgumentParser(description="Recompute the public Garnet-panel baseline and bootstrap.")
    parser.add_argument("--fixture", action="store_true", help="Also replay the locally supplied reviewer ZIP")
    parser.add_argument("--output", type=Path, help="Write the computed JSON to this path")
    args = parser.parse_args()
    # Enumerate every balanced random thinning in a small finite example.
    signs = np.array([[1,-1],[1,1],[-1,-1],[-1,1],[1,1]])
    thinned = []
    for assigned in combinations(range(5),2):
        mask=np.isin(range(5),assigned)
        thinned.append((signs[mask,0].mean()+signs[~mask,1].mean())/2)
    assert np.isclose(conditional_saving(signs,[2,3]),np.var(thinned)/2)
    out = public_results()
    if args.fixture:
        if not ARCHIVE.is_file():
            parser.error(f"place the reviewer-supplied {ARCHIVE.name} next to this script")
        with ZipFile(ARCHIVE) as archive:
            panel = json.loads(archive.read("frozen_panel.json"))["rows"]
            decoded = {r["run_id"]: r for r in json.loads(archive.read("decoded_runs.json"))}
            records, blocks = score_fixture(archive, panel, decoded)
        for baseline, row in zip(out["simulator_baselines"], panel, strict=True):
            assert baseline["seed"] == row["seed"]
            assert all(np.isclose(baseline[k], row["risk_reference"][arm], rtol=0, atol=1e-13)
                       for k, arm in [("direct", "D"), ("joint", "J"), ("separate", "S")])
        assert len(records) == 66 and len(blocks) == 18
        out.update(archive_sha256=sha256(ARCHIVE.read_bytes()).hexdigest(),
                   mock_joint_records=records, mock_paired_blocks=blocks)
    result = json.dumps(out, indent=2, allow_nan=False)
    if args.output:
        args.output.write_text(result + "\n")
    else:
        print(result)

if __name__ == '__main__':
    main()
