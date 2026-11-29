"""Check direct-parity reuse on archived and new all-Z records at unchanged budgets."""
from copy import deepcopy
from math import fsum
import json,sys
from design import HERE,LOCK,WIDE,digest,dump
sys.path.insert(0,str(WIDE/'joint-confirmation'))
from evaluate import build_inputs, counts, mag_indices, native, stream_seed
from paid_rule import get_template
from replay import read_observable,sample_classes
from c2_reuse import estimate

def req_for(w,seed):
    spec=deepcopy(get_template())
    spec['kwargs'].update(seed=seed,n_qubits=w,max_width=w,module_size=w//2)
    return native.case_from_spec(spec,shots=12000).instance

def postprocess(raw,targets,endpoint,w,weight):
    n=sum(raw.values())
    mask=targets[0][0][1]
    direct=read_observable(raw,targets[0])
    mag=read_observable(raw,targets[1])
    # second decoding via explicit bit signs for both logical coordinates
    ids=[j for j in range(w) if mask>>j&1]
    assert len(ids)==2 and targets[0][0][0]==1.
    z=fsum(v*(1-2*(int(key)>>ids[0]&1))*(1-2*(int(key)>>ids[1]&1)) for key,v in raw.items())/n
    avg=fsum(v*sum(1-2*(int(key)>>j&1) for j in range(w))/w for key,v in raw.items())/n
    assert abs(direct-z)<2e-15 and abs(mag-avg)<2e-15
    return dict(positive_parity=sum(v for bits,v in raw.items() if (int(bits)&mask).bit_count()%2==0),
                mask=int(mask),direct_endpoint=direct,fragment_endpoint=endpoint,
                blended_endpoint=(1-weight)*endpoint+weight*direct,magnetization=mag,mag_shots=n)

def new_record(w,seed,weight):
    req,compiled,targets,_,_,cut=build_inputs((w,seed,{},12000))
    if not cut:return None
    streams,polys,full=cut
    mag=set(mag_indices(polys,w)); n=sum(int(full[i]) for i in mag)
    indices=[i for i in range(len(full)) if i not in mag]
    ev=native.Evaluator(req.base.hardware,w).simulator
    pos=sample_classes(ev,streams,full,indices,w,seed,19)
    signed=[pos.get(i,0) for i in range(len(full))]
    c=float(estimate([polys[0]],signed,full)[0])
    raw=counts(ev,compiled,n,stream_seed(w,seed,19,10000))
    out=postprocess(raw,targets,c,w,weight)
    shots=sum(int(full[i]) for i in indices)+sum(raw.values())
    assert shots==12000
    return dict(width=w,seed=seed,shots=shots,all_z=raw,class_ids=indices,counts=[int(full[i]) for i in indices],
                positive=[int(pos[i]) for i in indices],**out)

if __name__=='__main__':
    d=json.loads(LOCK.read_text())
    old=json.loads((WIDE/'joint-confirmation/replay.json').read_text())['cases']
    previous=[]
    for r in old:
        arm=r['arms']['joint']
        if arm['action']!='joint':continue
        w=r['width']; seed=r['seed']
        req=req_for(w,seed)
        targets=[native.z_terms(req.targets[t]) for t in native.NAMES]
        out=postprocess(arm['magnetization_all_z'],targets,arm['estimates'][0],w,d['weights'][str(w)])
        assert abs(out['magnetization']-arm['estimates'][1])<2e-15
        assert sum(arm['ledger'])+out['mag_shots']==12000
        previous.append(dict(seed=seed,width=w,**out))
    records=[]
    for ws,seeds in d['seeds'].items():
        w=int(ws);rows=[]
        for seed in seeds:
            out=new_record(w,seed,d['weights'][ws])
            if out:rows.append(out)
            if len(rows)==4:break
        assert len(rows)==4
        records+=rows
    dump(HERE/'records.json',dict(design_sha256=digest(LOCK),archived=previous,new=records))
    print('Archived',len(previous),'new',len(records),'new sampled shots',sum(r['shots'] for r in records))
