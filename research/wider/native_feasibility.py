"""Enumerate exact eligibility under the workbook's random two-module tree generator."""
from collections import Counter
from fractions import Fraction
from itertools import product
import json
from pathlib import Path


def module_trees(n, offset):
    """With birth order held fixed, the independent uniform parent tuples are equiprobable."""
    for parents in product(*(range(j) for j in range(1,n))):
        yield frozenset((offset+p,offset+j) for j,p in enumerate(parents,start=1))


def pairings(wires):
    if not wires:
        yield frozenset()
        return
    a = wires[0]
    for i,b in enumerate(wires[1:], start=1):
        for others in pairings(wires[1:i]+wires[i+1:]):
            yield others | {(a,b)}


def enumerate_width(n):
    m = n//2
    groups = list(pairings(tuple(range(n))))
    per_uniform_pair, per_best_pair = Counter(), Counter()
    for first, second in product(module_trees(m,0),module_trees(m,m)):
        for a,b in product(range(m),range(m,n)):
            edges = first | second | {(a,b)}
            counts = Counter(len(edges-g) for g in groups)
            per_uniform_pair.update(counts)
            per_best_pair[min(counts)] += 1
    def summarize(counts):
        total = sum(counts.values())
        valid = sum(value for k,value in counts.items() if 6**k<=256)
        return dict(total=total,feasible=valid,probability=str(Fraction(valid,total)),
                    crossing_gate_counts=dict(sorted(counts.items())))
    return dict(pairings=len(groups),workbook=summarize(per_uniform_pair),matched=summarize(per_best_pair))


if __name__=='__main__':
    rows = {str(n):enumerate_width(n) for n in (6,8)}
    assert [rows[n]['workbook']['probability'] for n in ('6','8')] == ['8/27','4/945']
    assert [rows[n]['matched']['probability'] for n in ('6','8')] == ['1','4/9']
    Path(__file__).with_name('native-feasibility.json').write_text(json.dumps(rows,indent=2)+'\n')
    print(rows)
