"""Secondary application of the frozen two-look rule to all 1024 earlier six-qubit circuits."""
import json
import numpy as np
from design import HERE,WIDE,digest,dump
from experiment import early_score,stopping_summary

if __name__=='__main__':
    d=json.loads((HERE/'design.json').read_text())
    path=WIDE/'joint-confirmation/holdout.json'
    six=[r for r in json.loads(path.read_text())['cases'] if r['width']==6]
    max_error=0.
    for r in six:
        r['queried']=r['query']
        if r['queried']:
            r.update(early_score(r,d))
            max_error=max(max_error,abs(r['fixed']-r['paid']))
        else:r.update(fixed=r['joint'],early=r['joint'])
    assert max_error<1e-12
    result=stopping_summary(six,d)
    result.update(inherited=float(np.mean([r['joint'] for r in six])),count=len(six),
                  source_sha256=digest(path),max_fixed_risk_reproduction_error=max_error)
    dump('archived-stopping.json',result)
    print(result)
