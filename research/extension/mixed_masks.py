"""Exact moments for signed polynomial reconstructions using many masks per bitstring stream."""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path
import json
import sys

import numpy as np


def falling(n,r):
    return prod(range(n-r+1,n+1)) if n>=r else 0


def sign(bits,mask):
    return -1 if (bits&mask).bit_count()%2 else 1


def pair_moment(left,right,n,moment):
    """E[U_left U_right] on a single fixed-size stream of iid bitstrings."""
    d,e=len(left),len(right)
    if max(d,e)>n:
        raise ValueError("Too few shots for a distinct-index monomial")
    total=0
    for k in range(max(0,d+e-n),min(d,e)+1):
        count=falling(n,d+e-k)
        for a in combinations(range(d),k):
            for b in permutations(range(e),k):
                expected=prod(moment(left[i]^right[j]) for i,j in zip(a,b))
                expected*=prod(moment(m) for i,m in enumerate(left) if i not in a)
                expected*=prod(moment(m) for j,m in enumerate(right) if j not in b)
                total+=count*expected
    return total/Fraction(falling(n,d)*falling(n,e))


def polynomial_moments(targets,streams):
    """Words specify one tuple of masks per independent physical experiment."""
    @lru_cache(maxsize=None)
    def block(word,other):
        return prod(pair_moment(a,b,n,mean) for a,b,(n,mean) in zip(word,other,streams,strict=True))
    empty=tuple(() for _ in streams)
    means=[sum(c*block(w,empty) for c,w in terms) for terms in targets]
    cov=[[sum(c*d*block(w,z) for c,w in one for d,z in two)-means[i]*means[j]
          for j,two in enumerate(targets)] for i,one in enumerate(targets)]
    return means,cov


def evaluate(targets,raw):
    def term(word):
        value=1
        for masks,records in zip(word,raw,strict=True):
            draws=permutations(records,len(masks))
            total=sum(prod(sign(bits,mask) for bits,mask in zip(row,masks)) for row in draws)
            value*=Fraction(total,falling(len(records),len(masks)))
        return value
    return [sum(c*term(word) for c,word in terms) for terms in targets]


def finite_check():
    F=Fraction
    distributions=[tuple(map(Fraction,('1/10','3/10','2/10','4/10'))),
                   tuple(map(Fraction,('1/4','3/4')))]
    sizes=[3,2]
    targets=[
        [(F(3,4),((1,1,2),(1,))),(-F(1,5),((3,),()))],
        [(F(2,3),((2,3),(1,1))),(F(1,4),((1,2),())),(F(-1,8),((),()))]]
    def moments(dist):
        return lambda mask: sum(w*sign(bits,mask) for bits,w in enumerate(dist))
    mean,cov=polynomial_moments(targets,list(zip(sizes,map(moments,distributions))))
    e1=[F(0) for _ in targets]
    e2=[[F(0) for _ in targets] for _ in targets]
    count=0
    for raw in product(*(product(range(len(p)),repeat=n) for p,n in zip(distributions,sizes))):
        prob=prod(prod(dist[x] for x in samples) for dist,samples in zip(distributions,raw))
        v=evaluate(targets,raw)
        for i,a in enumerate(v):
            e1[i]+=prob*a
            for j,b in enumerate(v):
                e2[i][j]+=prob*a*b
        count+=1
    assert mean==e1 and cov==[[x-e1[i]*e1[j] for j,x in enumerate(row)] for i,row in enumerate(e2)]
    return dict(raw_datasets=count,mean=list(map(str,mean)),covariance=[[str(v) for v in row] for row in cov])


def direct_check():
    root=Path(__file__).resolve().parents[2]
    sys.path.insert(0,str(root/'benchmark'))
    from modular_moments import CASE, engine, load_suite, parity_mean, z_terms
    results=root/'benchmark/results'
    request=next(c for c in load_suite(results/'validation/suite/manifest.json') if c.case_id==CASE).instance
    qc=request.base.circuit.copy()
    qc.measure_all()
    compiled,=engine._compile([qc],request.base)
    @lru_cache(maxsize=None)
    def moment(mask):
        return parity_mean(compiled,mask,request.base.hardware)
    targets=[[(c,((mask,),)) for c,mask in z_terms(op)] for op in request.targets.values()]
    n=request.base.shots
    mean,cov=polynomial_moments(targets,[(n,moment)])
    archive=json.loads((results/'modular-moments.json').read_text())['grouped']
    check=np.array(archive['covariance_one_shot'])/n
    delta=float(np.max(np.abs(check-np.array(cov))))
    assert delta<1e-12
    assert np.allclose(mean,[x['mean'] for x in archive['shared'].values()],rtol=0,atol=1e-12)
    return dict(case=CASE,shots=n,targets=list(request.targets),mean=mean,covariance=cov,
                max_error_vs_archived=delta,unique_masks_evaluated=moment.cache_info().currsize)


if __name__=='__main__':
    out=dict(finite=finite_check(),archived_direct=direct_check())
    print(json.dumps(out,indent=2))
    Path(__file__).with_name('mixed_masks.json').write_text(json.dumps(out,indent=2)+'\n')
