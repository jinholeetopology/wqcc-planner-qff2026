"""Verify fixed-ledger budget windows with independent overlapping-subset moments."""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations_with_replacement
import json
from math import comb, fsum, prod
from pathlib import Path
from c2_reuse import load_records

HERE = Path(__file__).resolve().parent


def subset_cross_moment(a, b, n, mu):
    """Two independently chosen uniform subsets share j signs; equal signs square to one."""
    return sum(comb(a,j)*comb(n-a,b-j)*mu**(a+b-2*j)
               for j in range(max(0,b-(n-a)),min(a,b)+1)) / comb(n,b)


def target_variance(terms, means, counts):
    @lru_cache(maxsize=None)
    def cross(g, a, b):
        return subset_cross_moment(a,b,counts[g],means[g])
    words = [(c,dict(Counter(w))) for c,w in terms if w and c]
    contributions = []
    for (i,(c,a)),(j,(d,b)) in combinations_with_replacement(enumerate(words),2):
        overlap=a.keys() & b.keys()
        if not overlap:
            continue
        groups=a.keys() | b.keys()
        moment=prod(cross(g,a.get(g,0),b.get(g,0)) for g in groups)
        marginal=prod(means[g]**(a.get(g,0)+b.get(g,0)) for g in groups)
        contributions.append((1 if i==j else 2)*c*d*(moment-marginal))
    return fsum(contributions)


def repeated_example():
    # Each shot from the one class is +/-1 with expectation mu.
    mu = Fraction(6,25)
    y = Fraction(1,16)
    x = mu*mu
    def risk(n):
        return (x-y)**2 + 4*x*(1-x)/n + 2*(1-x)**2/(n*(n-1))
    def gap(n):
        return risk(n) - (1-y*y)/n
    p=(1+mu)/2
    enumerations=[]
    for n in range(2,17):
        brute = Fraction()
        for k in range(n+1):
            # Distinct unordered pairs have product +1 when both signs agree.
            estimate=Fraction(comb(k,2)+comb(n-k,2)-k*(n-k),comb(n,2))
            brute+=comb(n,k)*p**k*(1-p)**(n-k)*(estimate-y)**2
        assert brute==risk(n)
        enumerations.append(n)
    endpoints=(2,4,32440,32442)
    vals=[gap(n) for n in endpoints]
    assert vals[0]>0>vals[1] and vals[2]<0<vals[3]
    # Convexity in reciprocal budget makes these four comparisons sufficient
    # on the full feasible even grid; no finite upper search cutoff is needed.
    return dict(mean=str(mu),ideal=str(y),base_class_shots=2,
                exact_outcome_count_checks=enumerations,even_budget_cut_wins=[4,32440],
                signed_gaps={n:str(v) for n,v in zip(endpoints,vals)})


def main():
    doc,_,means,_,targets,_,bias=load_records()
    prior=json.loads((HERE/'c2-results.json').read_text())['baseline']['Jeffreys design, no pilots']
    base=prior['class_shots']
    assert sum(base)==12000 and len(base)==161
    direct=doc['grouped']['shared']
    records=[]
    for k in range(1,21):
        n=[k*m for m in base]
        cut=fsum(target_variance(t,means,n)+b*b for t,b in zip(targets,bias))/len(targets)
        direct_mse=fsum(r['variance']/k+r['bias']**2 for r in direct.values())/len(direct)
        records.append(dict(k=k,shots=sum(n),cut=float(cut),direct=direct_mse,gap=float(cut-direct_mse)))
    assert abs(records[0]['cut']-prior['pooled'])<1e-12
    for a,b,c in zip(records,records[1:],records[2:]):
        # The slopes decrease in this order because t = 1/k decreases.
        first=(b['gap']-a['gap'])/(1/b['k']-1/a['k'])
        second=(c['gap']-b['gap'])/(1/c['k']-1/b['k'])
        assert second<=first+1e-12
    limiting_gap=fsum(float(b*b) for b in bias)/len(bias)-fsum(r['bias']**2 for r in direct.values())/len(direct)
    assert records[0]['gap']<0 and limiting_gap<0
    result=dict(case=doc['case_id'],rule='fixed Jeffreys class totals replicated by integer k',
                direct='same-bitstring direct, linear per-target variance in 1/k',
                cut_formula='pairwise hypergeometric intersections of independently chosen subsets',
                limit_gap=limiting_gap,records=records,repeated_class=repeated_example())
    (HERE/'pooled_window.json').write_text(json.dumps(result,indent=2))
    print('archive',records[0],records[-1],limiting_gap)
    print('witness',result['repeated_class'])


if __name__=='__main__':
    main()
