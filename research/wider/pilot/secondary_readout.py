"""Historical mechanism intervention. Preserve the primary cut and its original budget."""
from concurrent.futures import ProcessPoolExecutor
import json
import numpy as np
from paid_rule import HERE, build_inputs


def grouped(row):
    width=row['width']
    *_,cut=build_inputs((width,row['seed'],{},12000))
    _,polys,full=cut
    primary={g for _,word in polys[0] for g in word}
    secondary=[]
    for coef,word in polys[1]:
        if coef==0: continue
        assert len(word)==1 and abs(coef-1/width)<1e-14
        secondary.append(word[0])
    assert len(set(secondary))==width and not primary.intersection(secondary)
    assert full.tolist()==row['matched']['ledger']
    c,d=row['matched'],row['direct']
    n=int(sum(full[g] for g in secondary))
    new_mag=d['bias'][1]**2+d['variance'][1]*12000/n
    grouped_mse=(new_mag+c['mse_by_target'][0])/2
    return dict(seed=row['seed'],mag_shots=n,primary_shots=12000-n,old_cut=c['mse'],direct=d['mse'],
                joint_cut=grouped_mse,primary_margin=c['mse_by_target'][0]-d['mse_by_target'][0],
                separate_variance=c['variance'][1],joint_variance=d['variance'][1]*12000/n,
                original_mag_mean=c['mean'][1],joint_mag_mean=d['mean'][1])


if __name__=='__main__':
    old=json.loads((HERE.parent/'native-confirmation.json').read_text())['cases']
    with ProcessPoolExecutor(max_workers=2) as pool:
        records=list(pool.map(grouped,[r for r in old if r['width']==6]))
    out={'cases':records,'means':{k:float(np.mean([r[k] for r in records])) for k in ('direct','old_cut','joint_cut')},
         'rescued':sum(r['old_cut']>r['direct']>r['joint_cut'] for r in records),
         'lower_than_old_cut':sum(r['joint_cut']<r['old_cut'] for r in records)}
    (HERE/'secondary-readout.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out['means'],out['rescued'],out['lower_than_old_cut'])
