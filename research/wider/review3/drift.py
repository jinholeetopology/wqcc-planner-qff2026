"""Recompute pilot-only miscalibration on the archived 162-count protocol."""
import json
from pathlib import Path
from scipy.optimize import brentq
from scipy.stats import binom
import numpy as np

here=Path(__file__).resolve().parent
rows=[r for r in json.loads((here.parent/'joint-confirmation/holdout.json').read_text())['cases'] if r['width']==6]
queried=[r for r in rows if r['query']]
p=np.array([(1+r['direct_means'][0])/2 for r in queried])
jd=np.array([r['direct_main']-r['joint_main'] for r in queried])
base=np.array([r['joint_main']-r['joint'] for r in queried])
def gaps(e):
    low=binom.cdf(162,256,np.clip(p-e,0,1))*jd
    high=binom.cdf(162,256,np.clip(p+e,0,1))*jd
    return [float(sum(base+y)/len(rows)) for y in (low,high,np.maximum(low,high))]
values={str(e):gaps(e) for e in (0,.005,.01,.02,.05)}
root=brentq(lambda x:gaps(x)[2],0,.05,xtol=1e-15)
assert abs(values['0'][2]-sum(r['paid']-r['joint'] for r in rows)/len(rows))<1e-14
output={'n':len(rows),'queried':len(queried),'epsilon_values_lower_higher_adverse':values,
        'adverse_zero':root}
(here/'drift.json').write_text(json.dumps(output,indent=2)+'\n')
print(output)
