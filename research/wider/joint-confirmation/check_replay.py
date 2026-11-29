"""Independently reread sampled counts, signed polynomials and every shot debit."""
from collections import Counter
from math import comb, fsum, prod
import json

from evaluate import HERE, LOCK, build_inputs, digest, dump
from replay import chosen


def z_value(raw,target):
    return fsum(n*c*(-1)**((int(z)&mask).bit_count()%2)
                for z,n in raw.items() for c,mask in target)/sum(raw.values())


def power(n,x,d):
    return fsum((-1)**(d-k)*comb(x,k)*comb(n-x,d-k) for k in range(d+1))/comb(n,d)


def poly_value(poly,data):
    return fsum(c*prod(power(*data[i],order) for i,order in Counter(word).items())
                for c,word in poly if c)


def main():
    source=json.loads((HERE/'holdout.json').read_text())['cases']
    data=json.loads((HERE/'replay.json').read_text())
    seed_rows=chosen(source)
    assert data['design_sha256']==digest(LOCK)
    assert [r['seed'] for r in data['cases']]==[r['seed'] for r in seed_rows]
    residual=0.
    total=0
    for r,test in zip(seed_rows,data['cases'],strict=True):
        w,s=r['width'],r['seed']
        _,_,targets,_,_,cut=build_inputs((w,s,{},12000))
        for name,arm in test['arms'].items():
            a=arm['action']
            if a=='direct':
                values=[z_value(arm['all_z'],t) for t in targets]
                spent=sum(arm['all_z'].values())
            else:
                _,polys,full=cut
                indices=arm['class_ids']
                assert len(set(indices))==len(indices)
                settings=dict(zip(indices,zip(arm['ledger'],arm['positive'],strict=True),strict=True))
                assert all(0<=k<=n for n,k in settings.values())
                spent=sum(arm['ledger'])
                values=[poly_value(polys[0],settings)]
                if a=='joint':
                    n=sum(arm['magnetization_all_z'].values())
                    assert n==r['mag_main' if name=='paid' else 'mag_full']
                    assert not set(indices).intersection(r['mag_indices'])
                    spent+=n
                    values.append(z_value(arm['magnetization_all_z'],targets[1]))
                else:
                    assert arm['ledger']==full.tolist()
                    values.append(poly_value(polys[1],settings))
            assert spent==arm['main'] and spent+arm['pilot']==12000
            if name=='paid' and arm['pilot']:
                assert arm['pilot']==256 and (a=='direct')==(test['pilot_positive']<=162)
            residual=max(residual,max(abs(x-y) for x,y in zip(values,arm['estimates'],strict=True)))
            total+=spent+arm['pilot']
    assert residual<1e-12 and total==data['shots']
    dump(HERE/'replay-check.json',dict(circuits=len(seed_rows),arms=data['arms'],shots=total,
                                      max_estimate_discrepancy=residual))
    print(len(seed_rows),data['arms'],total,residual)


if __name__=='__main__':
    main()
