"""Cluster-level uncertainty, conditional value of the observed pilot, and budget audit."""
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.stats import t

HERE=Path(__file__).resolve().parent


def analyze(rows,width):
    n=len(rows)
    gated=[r for r in rows if r['route']=='query']
    avg=lambda x:float(np.mean(x))
    estimates={key:avg([r[key] for r in rows]) for key in
               ('direct_full','graph','paid','certificate_only','cert_graph','static_gate','width_guard','oracle_full','oracle_main')}
    gap=np.array([r['paid']-r['graph'] for r in rows])
    se=gap.std(ddof=1)/np.sqrt(n)
    rng=np.random.default_rng(2026113050+width)
    bootstrap=gap[rng.integers(0,n,size=(19999,n))].mean(axis=1)
    q=np.array([r['prob_direct'] for r in gated])
    d=np.array([r['cut_main']-r['direct_main'] for r in gated])
    marginal=q.mean()
    blind_gap=float(np.sum((q-marginal)*d)/n)
    price=sum(r['selection_cost'] for r in rows)/n
    cures=sum(r['prob_direct']*max(0.,r['graph']-r['direct_full']) for r in rows)/n
    mistakes=sum(r['prob_direct']*max(0.,r['direct_full']-r['graph']) for r in rows)/n
    assert abs(np.mean(gap)-(price-cures+mistakes))<1e-15
    blind=estimates['paid']+blind_gap
    blind2=sum(r['paid'] if r['route']!='query' else marginal*r['direct_main']+(1-marginal)*r['cut_main']
               for r in rows)/n
    assert abs(blind2-blind)<2e-15
    info=dict(expected_reroutes=float(sum(q)),observed_reroutes=sum(r['sampled_action']=='direct' for r in gated),
              expected_rescued=sum(r['prob_direct'] for r in gated if r['graph']>r['direct_full']),
              expected_false_reroutes=sum(r['prob_direct'] for r in gated if r['graph']<r['direct_full']),
              expected_correct_decisions=sum(r['prob_direct'] if r['direct_main']<r['cut_main'] else 1-r['prob_direct'] for r in gated),
              observed_correct_decisions=sum((r['sampled_action']=='direct')==(r['direct_main']<r['cut_main']) for r in gated),
              gated_graph_losses=sum(r['graph']>r['direct_full'] for r in gated),
              gated_oracle_lower_than_graph=sum(min(r['cut_main'],r['direct_main'])<r['graph'] for r in gated),
              blind_same_frequency_mse=blind,blind_minus_informed=blind_gap)
    for r in rows:
        assert r['pilot_shots']+r['main_shots']==12000
        if 'main_ledger' in r:
            assert sum(r['main_ledger'])==r['main_shots'] and sum(r['full_ledger'])==12000
            assert min(r['main_ledger'])>=2
        assert 'pilot_positive' in r if r['route']=='query' else 'pilot_positive' not in r
    return dict(n=n,route_counts=dict(Counter(r['route'] for r in rows)),
                certificate_counts=dict(Counter(r['cap32'] for r in rows)),
                graph_losses=sum(r['graph']>r['direct_full']+1e-12 for r in rows),
                estimates=estimates,gap=avg(gap),paired_se=float(se),
                t975=(np.mean(gap)+np.array([-1,1])*t.ppf(.9875,n-1)*se).tolist(),
                bootstrap975=np.quantile(bootstrap,[.0125,.9875]).tolist(),
                fewer_equal_higher=[int(np.sum(gap<-1e-12)),int(np.sum(np.abs(gap)<=1e-12)),int(np.sum(gap>1e-12))],
                paid_minus_graph_percent=100*avg(gap)/estimates['graph'],
                decomposition=dict(rescued_risk=cures,false_reroute_cost=mistakes,shot_cost=price),pilot=info)


def main():
    source=json.loads((HERE/'holdout.json').read_text())
    design=json.loads((HERE/'design.json').read_text())
    assert source['design_sha256']==sha256((HERE/'design.json').read_bytes()).hexdigest()
    historical=set()
    for name in ('native-results.json','native-confirmation.json'):
        historical.update(r['seed'] for r in json.loads((HERE.parent/name).read_text())['cases'])
    allseeds={r['seed'] for r in source['cases']}
    assert len(allseeds)==512 and not allseeds.intersection(historical)
    result={}
    for w in (6,8):
        rows=[r for r in source['cases'] if r['width']==w]
        assert [r['seed'] for r in rows]==design['widths'][str(w)]['seeds']
        result[str(w)]=analyze(rows,w)
    out=dict(design_sha256=source['design_sha256'],widths=result)
    (HERE/'summary.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    main()
