"""Check every ledger and, on three cases, integrate each of the 65×193 pilot count pairs."""
import json
from math import comb,fsum
import numpy as np
from design import HERE,B,FIRST,LAST,K,dump,leaf_costs
from experiment import paired

d=json.loads((HERE/'design.json').read_text())
out=json.loads((HERE/'results.json').read_text())
rows=out['cases']
assert [r['seed'] for r in rows]==d['seeds']['6']+d['seeds']['8']
residual=0.
for r in rows:
    if not r['feasible']:
        assert r['joint']==r['reallocated']==r['direct']
        continue
    assert sum(r['original_endpoint_ledger'])+r['mag_full']==B
    assert sum(r['new_endpoint_ledger'])+r['new_mag']==B
    assert min(r['new_endpoint_ledger'])>=r['floor']
    assert all(a>=b for a,b in zip(r['new_endpoint_ledger'],r['original_endpoint_ledger'],strict=True))
    if not r['queried']:continue
    assert FIRST+sum(r['early_ledger'].values())==B
    assert LAST+sum(r['continuation_ledger'].values())==B
for r in [r for r in rows if r['queried']][:3]:
    p=(1+r['direct_means'][0])/2
    def probs(n):
        return [comb(n,k)*p**k*(1-p)**(n-k) for k in range(n+1)]
    first,more=probs(FIRST),probs(LAST-FIRST)
    da,ja=leaf_costs(r)
    terms=[]; terms_fixed=[]
    for i,pi in enumerate(first):
        for j,pj in enumerate(more):
            late=r['direct_main'] if i+j<=K else r['joint_main']
            if i<=d['early_direct_at_most']:risk=da
            elif i>=d['early_joint_at_least']:risk=ja
            else:risk=late
            terms.append(pi*pj*risk);terms_fixed.append(pi*pj*late)
    residual=max(residual,abs(fsum(terms)-r['early']),abs(fsum(terms_fixed)-r['fixed']))
assert residual<1e-12
six=[r for r in rows if r['width']==6]
gap=paired([r['early']-r['reallocated'] for r in six],1)
dump('audit.json',dict(n=len(rows),max_binomial_risk_error=residual,
                       early_minus_reallocated_descriptive=gap))
print(residual,gap)
