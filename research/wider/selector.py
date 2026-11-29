"""Pre-measurement risk-gap intervals for two fixed WQCC plans on the bridge panel."""
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from itertools import combinations, product
from math import comb, fsum
from pathlib import Path
from time import perf_counter
import argparse
import hashlib
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'extension'))
from c1_pauli import compress, local_step
DESIGN = json.loads((HERE/'selector-design.json').read_text())
ZERO = (0.0, 0.0)
ONE = (1.0, 1.0)


def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def scale(a, x):
    return (a*x[0], a*x[1]) if a >= 0 else (a*x[1], a*x[0])


def mul(x, y):
    four = (x[0]*y[0], x[0]*y[1], x[1]*y[0], x[1]*y[1])
    return min(four), max(four)


def square(x):
    low = 0.0 if x[0] <= 0 <= x[1] else min(abs(x[0]), abs(x[1]))**2
    return low, max(abs(x[0]), abs(x[1]))**2


def isum(terms):
    rows = list(terms)
    return fsum(l for l,h in rows), fsum(h for l,h in rows)


def iprod(terms):
    result = ONE
    for x in terms:
        result = mul(result, x)
    return result


def signed_range(value, tail, limit):
    clip = lambda z: max(-limit, min(limit,z))
    return clip(value-tail), clip(value+tail)


@lru_cache(maxsize=100000)
def transition(gate, physical, params, keep):
    """Compile a tiny Pauli transition table on just the physical gate support."""
    indices = tuple(2*q for q in physical)
    mask = sum(3 << i for i in indices)
    table = {}
    for digits in product(range(4),repeat=len(physical)):
        initial = sum(d << shift for d,shift in zip(digits,indices))
        table[initial] = [(sum(d << shift for d,shift in zip(out,indices)), value)
                          for out,value in local_step(gate,digits,params,keep)]
    return mask, table


def signed_moment(qc, mask, hardware, rates, cap, need_shift):
    """Bound the noisy measurement mean and optionally its signed noise shift."""
    if mask==0:
        return ONE, ZERO
    noisy={0:1.0}
    ideal, defect = ({0:1.0}, {}) if need_shift else ({},{})
    ntail=itail=dtail=0.0
    seen=set()
    for ins in reversed(qc.data):
        name=ins.operation.name
        if name=='barrier':
            continue
        qs=tuple(qc.find_bit(q).index for q in ins.qubits)
        retained=False
        if name=='measure':
            bit=qc.find_bit(ins.clbits[0]).index
            if bit in seen:
                raise ValueError("A classical bit was written twice.")
            seen.add(bit)
            retained=bool(mask & (1<<bit))
        support, table=transition(name,qs,tuple(ins.operation.params),retained)
        if name=='cx':
            rate=rates[tuple(sorted(qs))]
        elif name in ('x','sx'):
            rate=hardware.one_qubit_error*(1+0.1*qs[0])
        elif retained:
            rate=hardware.readout_error*(1+0.1*qs[0])
        else:
            rate=0.0
        def channel(label):
            return 1-2*rate if retained else (1-rate if label & support else 1.0)
        next_n=defaultdict(float)
        for lab, old in noisy.items():
            local=lab & support
            value=channel(lab)*old
            for changed,weight in table[local]:
                next_n[(lab^local)|changed]+=value*weight
        noisy,loss=compress(next_n,cap)
        ntail+=loss
        if need_shift:
            next_i,next_d=defaultdict(float),defaultdict(float)
            for lab in ideal.keys()|defect.keys():
                local=lab & support
                i=ideal.get(lab,0.0)
                atten=channel(lab)
                d=atten*defect.get(lab,0.0)+(atten-1)*i
                for changed,weight in table[local]:
                    new=(lab^local)|changed
                    next_i[new]+=i*weight
                    next_d[new]+=d*weight
            ideal,i_loss=compress(next_i,cap)
            defect,d_loss=compress(next_d,cap)
            dtail+=2*rate*itail+d_loss
            itail+=i_loss
    alternating=sum(1<<(2*q) for q in range(qc.num_qubits))
    def contract(poly):
        # Digits 0 (I) and 3 (Z) have equal low and high bits.
        return fsum(c for label,c in poly.items() if (label^(label>>1)) & alternating == 0)
    return signed_range(contract(noisy),ntail,1.0),signed_range(contract(defect),dtail,2.0)


def cut_moments(terms,means,counts):
    """Bound the polynomial mean and its complete U-statistic variance."""
    canonical=defaultdict(float)
    for coef,word in terms:
        canonical[tuple(sorted(word))]+=coef
    mean=ZERO
    derivatives=defaultdict(lambda:defaultdict(float))
    for word,coef in canonical.items():
        if coef==0.0:
            continue
        mean=add(mean, scale(coef,iprod(means[g] for g in word)))
        for degree in range(1,len(word)+1):
            for ii in combinations(range(len(word)),degree):
                selected=tuple(word[i] for i in ii)
                remainder=tuple(g for j,g in enumerate(word) if j not in ii)
                derivatives[selected][remainder]+=coef
    var=ZERO
    for chosen,poly in derivatives.items():
        coeff=isum(scale(c,iprod(means[g] for g in w)) for w,c in poly.items() if c)
        factors=[]
        for g,b in Counter(chosen).items():
            lo,hi=square(means[g])
            denom=comb(int(counts[g]),b)
            factors.append(((max(0.,1-hi))**b/denom,(max(0.,1-lo))**b/denom))
        var=add(var,mul(square(coeff),iprod(factors)))
    return mean,var


def direct_moments(terms,base,delta,shots):
    mu=isum(scale(c,base[m]) for c,m in terms)
    shift=isum(scale(c,delta[m]) for c,m in terms)
    second=defaultdict(float)
    for c,m in terms:
        for d,n in terms:
            second[m^n]+=c*d
    var=add(isum(scale(w,base[m]) for m,w in second.items()),scale(-1,square(mu)))
    return mu,shift,(max(0.,var[0])/shots,max(0.,var[1])/shots)


def loss_gap(displacement,bias):
    # (b+s)^2-b^2 is linear in b and convex in s for fixed b.
    values=[]
    for b in bias:
        for x in (*displacement,max(displacement[0],min(displacement[1],-b))):
            values.append(x*(2*b+x))
    return min(values),max(values)


def bounds(case,hardware,rates,cap):
    target_masks={m for group in case.target_terms for c,m in group}
    masks=target_masks|{a^b for group in case.target_terms for _,a in group for _,b in group}
    direct_data={m:signed_moment(case.direct,m,hardware,rates,cap,m in target_masks) for m in masks}
    base={m:value[0] for m,value in direct_data.items()}
    delta={m:value[1] for m,value in direct_data.items()}
    cut=[signed_moment(q,mask,hardware,rates,cap,False)[0] for q,mask in case.streams]
    gaps=[]
    for terms,poly in zip(case.target_terms,case.polynomials,strict=True):
        md,bd,vd=direct_moments(terms,base,delta,DESIGN['budget'])
        mc,vc=cut_moments(poly,cut,case.ledger)
        gaps.append(add(loss_gap(add(mc,scale(-1,md)),bd),add(vc,scale(-1,vd))))
    return scale(1/len(gaps),isum(gaps))


def score_one(inputs):
    from bridge_experiment import build_case,rates_for,HARDWARE
    width,seed,regime,profiles=inputs
    case=build_case(width,seed,regime)
    assert sum(case.ledger)==DESIGN['budget']
    rows=[]
    for name in profiles:
        rates=rates_for(width,name)
        for cap in DESIGN['caps']:
            t=perf_counter()
            lo,hi=bounds(case,HARDWARE,rates,cap)
            action='cut' if hi < -1e-10 else ('direct' if lo > 1e-10 else 'unresolved')
            rows.append(dict(width=width,seed=seed,regime=regime,profile=name,cap=cap,
                             lower=lo,upper=hi,status=action,seconds=perf_counter()-t))
    return rows


def main(workers):
    spec=json.loads((HERE/'bridge-design.json').read_text())
    inputs=[(w,s,r,spec['profiles']) for w,s,r in product(spec['widths'],spec['seeds'],spec['regimes'])]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        rows=[]
        for batch in pool.map(score_one,inputs):
            rows.extend(batch)
            print(batch[0]['width'],batch[0]['seed'],batch[0]['regime'],flush=True)
    output=dict(design_sha256=hashlib.sha256((HERE/'selector-design.json').read_bytes()).hexdigest(),
                bridge_sha256=hashlib.sha256((HERE/'bridge-design.json').read_bytes()).hexdigest(),rows=rows)
    (HERE/'selector-results.json').write_text(json.dumps(output,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--workers',type=int,default=2)
    main(p.parse_args().workers)
