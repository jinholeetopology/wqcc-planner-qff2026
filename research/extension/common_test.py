"""Matched final panel for the model-based and calibrated two-action selectors."""
import hashlib
import json
import math
from pathlib import Path
import c1_pauli as pauli
import c3_switch as switch

HERE = Path(__file__).resolve().parent
DIRECT = 'direct|direct'
CUT = 'structured_cut|direct'
DESIGN = dict(
    seeds=list(range(1962401,1962413)), per_family=3, cap=32, budget=12000,
    panel=['left','center'], families=['qaoa','spin','variational','modular'],
    action_names=[DIRECT,CUT], cap_rule='strictly smaller upper risk, direct on ties',
    stochastic_rule='the previously calibrated C3 selection, with no refitting',
    hybrid='Use the C3-approved cut only if C1 at cap 32 also prefers it over direct.',
    primary='Equal-weight population MSE on a new balanced descriptive panel.',
)


def select(upper, guard):
    defect = upper[CUT] < upper[DIRECT]
    return {'direct':DIRECT, 'model_two':CUT if defect else DIRECT,
            'calibrated_two':CUT if guard else DIRECT, 'intersection':CUT if (guard and defect) else DIRECT}


def main():
    guard_file = HERE/'c3_results.json'
    design = dict(DESIGN, calibrated= json.loads(guard_file.read_text())['selected'],
                  model_sha256=hashlib.sha256(Path(pauli.__file__).read_bytes()).hexdigest(),
                  calibration_sha256=hashlib.sha256(guard_file.read_bytes()).hexdigest())
    design_file = HERE/'common_design.json'
    if design_file.exists() and json.loads(design_file.read_text()) != design:
        raise ValueError('Existing design does not match')
    design_file.write_text(json.dumps(design,indent=2)+'\n')
    bases = {s['kwargs']['family']:s for s in pauli.specs()}
    rows=[]
    for i,seed in enumerate(design['seeds']):
        family=design['families'][i//design['per_family']]
        template = bases[family]
        spec = dict(template,case_id=f'common-{seed}',kwargs=dict(template['kwargs'],seed=seed))
        profiles = pauli.test_case(spec,'common')
        for panel, row in profiles.items():
            upper = {p:row['pairs'][p][design['cap']]['upper'] for p in (DIRECT,CUT)}
            chosen = select(upper,switch.permits(design['calibrated'],family,panel))
            chosen['model_all_nine'] = row['choices'][str(design['cap'])]
            chosen['oracle_two'] = min((DIRECT,CUT),key=lambda p:row['pairs'][p]['actual'])
            chosen['oracle_nine'] = row['choices']['oracle']
            loss = {key:row['pairs'][plan]['actual'] for key,plan in chosen.items()}
            rows.append(dict(family=family,seed=seed,profile=panel,upper=upper,chosen=chosen,loss=loss))
    root_risk = {key:math.sqrt(sum(r['loss'][key] for r in rows)/len(rows)) for key in rows[0]['loss']}
    switched = {key:sum(r['chosen'][key]!=DIRECT for r in rows) for key in root_risk}
    harms = {key:sum(r['loss'][key]>r['loss']['direct']+1e-12 for r in rows) for key in root_risk}
    data=dict(root_risk=root_risk, switched_profiles=switched, harmful_profiles=harms, records=rows)
    (HERE/'common_results.json').write_text(json.dumps(data,indent=2)+'\n')
    print(root_risk, switched, harms)


if __name__ == '__main__':
    main()
