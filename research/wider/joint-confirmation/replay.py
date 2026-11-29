"""Execute the frozen replay sample in Aer. Each reported arm spends exactly 12000 shots."""
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from math import fsum
import json

import numpy as np

from evaluate import HERE, LOCK, build_inputs, counts, digest, dump, load_design, mag_indices, native, positive_count, stream_seed
from c2_reuse import estimate


def read_observable(raw,target):
    n=sum(raw.values())
    return fsum(c*(2*positive_count(raw,mask)/n-1) for c,mask in target)


def sample_classes(ev,streams,ledger,indices,w,seed,stage):
    groups=defaultdict(list)
    for i in indices:
        groups[int(ledger[i])].append(i)
    output={}
    for group,(n,ids) in enumerate(groups.items()):
        rs=ev.run([streams[i].circuit for i in ids],shots=n,seed_simulator=stream_seed(w,seed,stage,group)).result()
        assert rs.success
        for pos,i in enumerate(ids):
            raw=rs.get_counts(pos).int_outcomes()
            assert sum(raw.values())==n
            output[i]=positive_count(raw,streams[i].parity_mask)
    return output


def run(row):
    w,s=row['width'],row['seed']
    b=row['pilot_shots']+row['main_shots']
    req,compiled,targets,_,_,cut=build_inputs((w,s,{},b))
    ev=native.Evaluator(req.base.hardware,w).simulator
    if cut:
        streams,polys,full=cut
        assert full.tolist()==row['full_ledger'] and mag_indices(polys,w)==row['mag_indices']
    arms={}
    for stage,name in enumerate(['separate','joint']+(['paid'] if w==6 else []),start=3):
        action=row['observed_branch'] if name=='paid' else name if cut else 'direct'
        pilot=row['pilot_shots'] if name=='paid' else 0
        m=b-pilot
        if action=='direct':
            raw=counts(ev,compiled,m,stream_seed(w,s,stage))
            values=[read_observable(raw,target) for target in targets]
            detail=dict(all_z=raw)
            spent=sum(raw.values())
        else:
            ledger=row['main_ledger'] if name=='paid' else row['full_ledger']
            mag=set(row['mag_indices'])
            ids=[i for i in range(len(ledger)) if action=='separate' or i not in mag]
            positive=sample_classes(ev,streams,ledger,ids,w,s,stage)
            measured=[positive.get(i,0) for i in range(len(ledger))]
            spent=sum(ledger[i] for i in ids)
            detail=dict(class_ids=ids,ledger=[ledger[i] for i in ids],positive=[positive[i] for i in ids])
            if action=='separate':
                values=estimate(polys,measured,ledger).tolist()
            else:
                n_mag=sum(ledger[i] for i in mag)
                raw=counts(ev,compiled,n_mag,stream_seed(w,s,stage,10000))
                values=[float(estimate([polys[0]],measured,ledger)[0]),read_observable(raw,targets[1])]
                detail['magnetization_all_z']=raw
                spent+=sum(raw.values())
        assert spent==m and spent+pilot==b==12000
        arms[name]=dict(action=action,pilot=pilot,main=spent,estimates=values,
                        squared_loss=float(np.mean((np.array(values)-row['ideal'])**2)),**detail)
    return dict(width=w,seed=s,pilot_positive=row.get('pilot_positive'),arms=arms)


def chosen(rows):
    out=set()
    for w in (6,8):
        valid=[r for r in rows if r['width']==w and r['feasible']]
        out.update(r['seed'] for r in valid[:4])
    out.update(r['seed'] for r in [r for r in rows if r['width']==8 and not r['feasible']][:2])
    for branch in ('direct','joint'):
        matches=[r for r in rows if r['query'] and r['observed_branch']==branch]
        if matches: out.add(matches[0]['seed'])
    return [r for r in rows if r['seed'] in out]


if __name__=='__main__':
    design=load_design()
    source=json.loads((HERE/'holdout.json').read_text())
    assert digest(LOCK)==source['design_sha256']
    with ProcessPoolExecutor(max_workers=4) as pool:
        replay=list(pool.map(run,chosen(source['cases'])))
    arms=[a for r in replay for a in r['arms'].values()]
    dump(HERE/'replay.json',dict(design_sha256=digest(LOCK),cases=replay,arms=len(arms),
                                shots=sum(a['pilot']+a['main'] for a in arms)))
    print('cases',len(replay),'arms',len(arms),'shots',12000*len(arms))
