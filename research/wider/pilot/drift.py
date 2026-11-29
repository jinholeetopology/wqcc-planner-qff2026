"""Secondary stress test. Perturb only pilot parity probability, holding main-stage laws fixed."""
import json
from pathlib import Path
import numpy as np
from scipy.stats import binom
from scipy.optimize import brentq

HERE=Path(__file__).resolve().parent


def mean_worst(rows,epsilon):
    values=[]
    for r in rows:
        if r['route']!='query':
            values.append(r['paid']-r['graph'])
            continue
        p=(1+r['direct_mean'][0])/2
        lo,hi=max(0.,p-epsilon),min(1.,p+epsilon)
        k,m=r['positive_count_cutoff'],r['pilot_shots']
        # Pr(return to direct) decreases with p.
        q=binom.cdf(k,m,lo if r['direct_main']>r['cut_main'] else hi)
        values.append(q*r['direct_main']+(1-q)*r['cut_main']-r['graph'])
    return float(np.mean(values))


if __name__=='__main__':
    data=json.loads((HERE/'holdout.json').read_text())['cases']
    output={}
    for w in (6,8):
        rows=[r for r in data if r['width']==w]
        levels=[0,.01,.025,.05,.10,1.]
        worst=[mean_worst(rows,e) for e in levels]
        assert np.all(np.diff(worst)>=-1e-15)
        root=brentq(lambda x:mean_worst(rows,x),0,1) if worst[0]<0<worst[-1] else None
        output[str(w)]={'levels':levels,'worst_paid_minus_graph':worst,'first_zero':root}
    (HERE/'drift-results.json').write_text(json.dumps(output,indent=2)+'\n')
    print(output)
