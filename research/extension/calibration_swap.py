"""Rescore fixed C1 actions when the planner receives the opposite hotspot map."""
from collections import defaultdict
from math import fsum, sqrt
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent


def analyze(circuits):
    rows = []
    for circuit, profiles in circuits.items():
        cohort = circuit.split('-', 1)[0]
        # A robust action must be the same under both possible map messages.
        names = list(profiles['left']['pairs'])
        assert set(names) == set(profiles['center']['pairs'])
        def rank(name):
            return (max(p['pairs'][name]['32']['upper'] for p in profiles.values()),
                    name.count('direct') * -1, names.index(name))
        robust = min(names, key=rank)
        for actual, stale in [('left','center'),('center','left')]:
            truth = profiles[actual]
            chosen = {'direct':'direct|direct', 'correct':truth['choices']['32'],
                      'swapped':profiles[stale]['choices']['32'], 'minimax':robust}
            rows.append(dict(circuit=circuit, cohort=cohort, actual_map=actual, chosen=chosen,
                             mse={k:truth['pairs'][p]['actual'] for k,p in chosen.items()}))
    return rows


def summarize(rows):
    subsets = defaultdict(list)
    for row in rows:
        subsets[row['cohort']].append(row)
    by_cohort = {}
    for cohort, cases in subsets.items():
        mse = {k:fsum(row['mse'][k] for row in cases)/len(cases) for k in cases[0]['mse']}
        slope = mse['swapped'] - mse['correct']
        by_cohort[cohort] = dict(profiles=len(cases), mean_mse=mse,
                                 root_risk={k:sqrt(v) for k,v in mse.items()},
                                 break_even_flip_probability_vs_direct=(mse['direct']-mse['correct'])/slope
                                 if slope > 0 else None)
    return by_cohort


if __name__ == '__main__':
    cases = json.loads((HERE/'c1_results.json').read_text())['cases']
    rows = analyze(cases)
    out = dict(design='Retrospective stress test on frozen actions. A stale message names the opposite hotspot. '
                      'The robust competitor minimizes the maximum model upper risk across both hotspot maps.',
               by_cohort=summarize(rows), rows=rows)
    (HERE/'calibration_swap.json').write_text(json.dumps(out, indent=2)+'\n')
    print(json.dumps(out['by_cohort'],indent=2))
