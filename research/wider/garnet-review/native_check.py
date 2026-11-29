"""Replay the reviewer's native programs and fault controls from the versioned fixture."""
from math import fsum, prod
import json
import sys
from zipfile import ZipFile
import numpy as np
from followup import ARCHIVE, HERE

# Use the supplied keyed Born-branch implementation against the saved independent laws.
if not ARCHIVE.is_file():
    sys.exit(f"Place the reviewer-supplied {ARCHIVE.name} next to this script.")
sys.path.insert(0,str(ARCHIVE))
from native import branch_records, gate_loci, moment, original_law


def fold(recipes, means):
    return fsum(c * prod(means[j] for j in ids) for c, ids in recipes)


def verify(row, architecture):
    direct=original_law(row["logical_gates"],row["width"])
    zz=moment(direct,row["target"])
    means, terminal = {}, {}
    law_errors, site_errors = [], []
    signed_followed_by_gate=0
    for stream in row["fragments"]:
        program=stream["program"]
        gate_loci(program,architecture)
        probs, _, _, last = branch_records(program,stream["destinations"],stream["nbits"])
        law_errors.append(max(abs(probs-np.array(stream["reference_prob"]))))
        idx=stream["id"]
        means[idx]=moment(probs,stream["mask"])
        terminal[idx]=moment(probs,stream["mask"] & last)
        measured=set()
        for op in program:
            if op["name"]=="measure":
                bits=stream["destinations"][op["args"]["key"]]
                measured.update(q for q,b in zip(op["locus"],bits,strict=True) if stream["mask"] & (1<<b))
            elif measured.intersection(op["locus"]):
                signed_followed_by_gate+=1
                break
        if row["seed"]==534553903 and idx==91:
            witness=dict(correct=means[idx],last=moment(probs,1),constant=1.0)
    for s in row["sites"]:
        assert s["program"][:-1]==row["full_program"][:-1]
        gate_loci(s["program"],architecture)
        probs,*_=branch_records(s["program"],s["destinations"],s["nbits"])
        site_errors.append(abs(moment(probs,s["mask"])-moment(direct,1<<s["wire"])))
    endpoint=fold(row["recipes"],means)
    assert max(max(law_errors),max(site_errors),abs(endpoint-zz))<1e-13
    out=dict(seed=row["seed"],streams=len(means),signed_read_before_gate=signed_followed_by_gate,
             endpoint=endpoint, direct=zz,error=abs(endpoint-zz),sites=len(site_errors),
             max_site_error=max(site_errors), max_distribution_error=max(law_errors),
             terminal_only_endpoint=fold(row["recipes"],terminal),
             changed_streams=sum(abs(means[i]-terminal[i])>1e-10 for i in means),
             max_sign_change=max(abs(means[i]-terminal[i]) for i in means))
    if row["seed"]==534553903:
        out["stream91"]={k:dict(sign=v,endpoint=fold(row["recipes"],dict(means)|{91:v})) for k,v in witness.items()}
    return out

if __name__=="__main__":
    with ZipFile(ARCHIVE) as z:
        data=json.loads(z.read("frozen_panel.json"))
    results=[verify(r,data["architecture"]) for r in data["rows"]]
    (HERE/"native-check.json").write_text(json.dumps(results,indent=2)+'\n')
    for r in results:
        print(r["seed"],r["streams"],r["signed_read_before_gate"],r["error"],r["max_site_error"])
