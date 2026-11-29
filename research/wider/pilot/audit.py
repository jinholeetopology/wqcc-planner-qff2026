"""Compare full-budget risks with the original evaluator and verify saved shot counts."""
import json
from math import comb, fsum

import numpy as np
from paid_rule import HERE, native, get_template


def main():
    design=json.loads((HERE/'design.json').read_text())
    rows=json.loads((HERE/'holdout.json').read_text())['cases']
    replays=json.loads((HERE/'aer-replay.json').read_text())['cases']
    lookup={r['seed']:r for r in rows}
    expected=set()
    original_cfg=json.loads(native.DESIGN.read_text())
    errors=[]
    for w in (6,8):
        group=[r for r in rows if r['width']==w]
        gated=[r for r in group if r['route']=='query']
        expected.update(r['seed'] for r in group[:8]+gated[:4])
        for s in dict.fromkeys([group[0]['seed'],gated[0]['seed']]):
            fresh=native.case_result(get_template(),s,w,'fresh',original_cfg)
            r=lookup[s]
            errors.extend([abs(fresh['direct']['mse']-r['direct_full']),
                           abs(fresh['matched']['mse_with_fallback']-r['graph'])])
    assert max(errors)<1e-10
    assert expected=={r['seed'] for r in replays}
    max_prob_error=0.
    for r in rows:
        k=r.get('positive_count_cutoff')
        if k is None: continue
        m=r['pilot_shots']
        assert m==256 and r['main_shots']==11744
        assert (r['sampled_action']=='direct')==(r['pilot_positive']<=k)
        p=(1+r['direct_mean'][0])/2
        by_sum=fsum(comb(m,j)*p**j*(1-p)**(m-j) for j in range(k+1))
        max_prob_error=max(max_prob_error,abs(r['prob_direct']-by_sum))
    assert max_prob_error<1e-12
    for replay in replays:
        r=lookup[replay['seed']]
        for key in ('graph','paid'):
            arm=replay[key]
            assert arm['pilot']+arm['main']==design['budget']
            if arm['action']=='cut':
                assert sum(arm['ledger'])==arm['main'] and all(0<=k<=n for k,n in zip(arm['positive'],arm['ledger'],strict=True))
            else:
                assert sum(arm['counts'].values())==arm['main']
            assert abs(np.mean((np.array(arm['estimate'])-r['ideal'])**2)-arm['loss'])<1e-13
    output=dict(n_circuits=len(rows),replay_pairs=len(replays),replay_arms=2*len(replays),
                paired_physical_shots=2*len(replays)*design['budget'],
                standalone_or_reused_pilot_shots=256*sum(r['route']=='query' for r in rows),
                independent_risk_checks=len(errors),max_original_risk_discrepancy=max(errors),
                max_binomial_discrepancy=max_prob_error)
    secondary=HERE/'grouped-holdout.json'
    if secondary.exists():
        groups=json.loads(secondary.read_text())['cases']
        assert len(groups)==len(rows)
        checked=lower_variance=bias_reversals=0
        for r,g in zip(rows,groups,strict=True):
            assert (r['seed'],r['width'])==(g['seed'],g['width'])
            if 'mag_full' not in g:
                assert g['group_graph']==r['direct_full']==g['group_paid']
                continue
            assert 0<g['mag_main']<=g['mag_full']<=12000
            dv=12000*r['direct_variance'][1]/g['mag_full']-r['cut_variance'][1]
            db=(r['direct_mean'][1]-r['ideal'][1])**2-(r['cut_mean'][1]-r['ideal'][1])**2
            assert abs((dv+db)/2-(g['group_graph']-r['graph']))<1e-12
            checked+=1
            lower_variance+=dv<0
            bias_reversals+=(dv<0 and dv+db>1e-12)
        output.update(grouped_feasible_checked=checked,grouped_mag_variance_lower=lower_variance,
                      grouped_variance_saving_reversed_by_bias=bias_reversals)
    (HERE/'audit.json').write_text(json.dumps(output,indent=2)+'\n')
    print(output)


if __name__=='__main__':
    main()
