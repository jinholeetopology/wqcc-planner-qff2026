"""Shared physical parity streams for fixed and pilot-adaptive circuit cuts."""
from __future__ import annotations

from collections import Counter, defaultdict
from itertools import combinations, product
from math import comb, fsum, prod, sqrt
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "benchmark"))
from pilot_allocation import greedy_from_pilots

RESULTS = ROOT / "benchmark/results"
DESIGN = {
    "case": "validation-modular-direct-feasible-0",
    "budget": 12000,
    "pilot": 8,
    "repetitions": 128,
    "seed": 7286231,
    "pooling": "Use the archived compiled physical circuit-and-parity signature, independent of any parity means.",
    "fixed_ledgers": ["official coefficients", "disjoint minimax", "uniform classes", "class slope envelope"],
    "pilot_rules": ["original disjoint pilot allocator, symmetrize main", "class slope at shrunken pilot means"],
    "stage_mixture": "Pilot weight = (physical pilot shots)/(total budget), fixed before all outcomes.",
    "additional_optimization": "Exploratory reanalysis of the same archived circuit using independent Jeffreys parity priors and a posterior average of exact sampling variance. All rules use class keys and pilot counts only, except the explicitly labeled hindsight allocation.",
    "scope": "Post-hoc evaluation on a previously investigated circuit, without treating it as held out.",
}


def estimate_power(positive, size, degree):
    """Unbiased parity power using unordered distinct shot indices."""
    if degree > size:
        raise ValueError("Insufficient shots for degree")
    return sum((-1)**(degree-j) * comb(positive, j) * comb(size-positive, degree-j)
               for j in range(degree+1)) / comb(size, degree)


def estimate(targets, positive, n):
    return np.array([fsum(c * prod(estimate_power(positive[g], n[g], degree)
                                    for g, degree in Counter(word).items())
                              for c, word in terms) for terms in targets])


def derivative_coefficients(targets, means):
    """Coefficient vector for each centered, symmetrized monomial."""
    out = defaultdict(lambda: np.zeros(len(targets)))
    for t, terms in enumerate(targets):
        for c, word in terms:
            for order in range(1, len(word)+1):
                for positions in combinations(range(len(word)), order):
                    beta = tuple(sorted(word[j] for j in positions))
                    out[beta][t] += c * prod(means[g] for j,g in enumerate(word) if j not in positions)
    return dict(out)


class Population:
    def __init__(self, targets, means):
        deriv = derivative_coefficients(targets, means)
        self.blocks = []
        for order in sorted(set(map(len, deriv))):
            terms=[(b,d) for b,d in deriv.items() if len(b)==order]
            groups = np.array([b for b,_ in terms], dtype=int)
            rank = np.array([[b[:i].count(g) for i,g in enumerate(b)] for b,_ in terms])
            factors = np.prod((1-means[groups]**2)*(rank+1), axis=1)
            second = np.array([np.outer(d,d) for _,d in terms])
            self.blocks.append((groups,rank,factors[:,None,None]*second))

    def covariance(self,n):
        n=np.asarray(n)
        parts = []
        for groups,rank,coefficients in self.blocks:
            denom = np.prod(n[groups]-rank,axis=1, dtype=float)
            if np.min(denom) <= 0: raise ValueError("stream too small")
            parts.append(np.sum(coefficients/denom[:,None,None],axis=0))
        return sum(parts)


def self_check():
    # Repeated class inside one monomial, shared classes across outputs, signed coefficients.
    targets = [[(.75,(0,0,1)),(-.25,(1,))],[(1.,(0,1)),(.5,())]]
    n=np.array([4,3])
    mu=np.array([-.38,.6])
    truth=np.array([sum(c*prod(mu[g] for g in w) for c,w in v) for v in targets])
    cov=np.zeros((2,2)); mean=np.zeros(2)
    for counts in product(range(5), range(4)):
        prob=prod(comb(int(N),k)*((1+m)/2)**k*((1-m)/2)**(N-k) for k,N,m in zip(counts,n,mu))
        out=estimate(targets,counts,n)
        mean+=prob*out
        cov+=prob*np.outer(out-truth,out-truth)
    assert np.allclose(mean,truth,atol=2e-14)
    assert np.allclose(cov,Population(targets,mu).covariance(n),atol=2e-14)


def apportioned(weights, budget, minimum=2):
    """Largest remainder after a compulsory floor, using no evaluation data."""
    extra=budget-minimum*len(weights)
    if extra<0: raise ValueError("infeasible allocation")
    weights=np.asarray(weights,dtype=float)
    if not np.any(weights): weights=np.ones(len(weights))
    quotas=extra*weights/weights.sum()
    out=np.floor(quotas).astype(int)
    missing=extra-int(out.sum())
    order=np.argsort(-(quotas-out),kind='stable')
    out[order[:missing]]+=1
    return out+minimum



class LedgerObjective:
    """Posterior-averaged sampling variance of a multilinear parity reconstruction."""
    def __init__(self, targets, means, uncertainty):
        self.size = len(means)
        deriv = derivative_coefficients(targets, means)
        weights = defaultdict(float)
        mean_noise = np.maximum(0, 1-means**2-uncertainty)
        for term, d in deriv.items():
            assert len(set(term)) == len(term)
            for size in range(1, len(term)+1):
                for kept in combinations(term, size):
                    factor=prod(mean_noise[g] for g in kept)*prod(uncertainty[g] for g in term if g not in kept)
                    weights[kept] += float(np.mean(d*d))*factor
        self._set_weights(weights)

    def _set_weights(self, weights):
        active = [(k,v) for k,v in weights.items() if v>0]
        order = max(map(lambda pair:len(pair[0]),active))
        self.index=np.array([list(k)+[self.size]*(order-len(k)) for k,v in active])
        self.rank=np.array([[k[:i].count(g) for i,g in enumerate(k)]+[0]*(order-len(k)) for k,v in active])
        self.weights=np.array([v for k,v in active])*np.prod(self.rank+1,axis=1)

    @classmethod
    def symmetric_prior(cls, targets, size):
        """Integrate squared sensitivities over independent Jeffreys parity priors."""
        from math import lgamma, exp, pi
        contributions=defaultdict(lambda:defaultdict(lambda:np.zeros(len(targets))))
        for t, terms in enumerate(targets):
            for c, word in terms:
                for order in range(1,len(word)+1):
                    for ids in combinations(range(len(word)),order):
                        kept=tuple(sorted(word[i] for i in ids))
                        rest=tuple(sorted(g for i,g in enumerate(word) if i not in ids))
                        contributions[kept][rest][t]+=c
        weights={}
        for kept, poly in contributions.items():
            powers=Counter(kept)
            energy=0.
            for i,(a,ca) in enumerate(poly.items()):
                for j,(b,cb) in enumerate(poly.items()):
                    if j<i: continue
                    coeff=float(ca@cb/len(targets))*(1 if i==j else 2)
                    if coeff==0: continue
                    exponents=Counter(a+b)
                    moment=1.
                    for g in set(exponents)|set(powers):
                        k=exponents[g]; beta=powers[g]
                        if k%2:
                            moment=0.
                            break
                        h=(k+1)/2; l=beta+.5
                        moment*=exp(lgamma(h)+lgamma(l)-lgamma(h+l))/pi
                    energy+=coeff*moment
            if energy < -1e-12: raise ArithmeticError("negative variance component")
            weights[kept]=max(0.,energy)
        result=cls.__new__(cls)
        result.size=size
        result._set_weights(weights)
        return result


    def value_gradient(self, count):
        counts=np.append(count,1.)
        denominators=counts[self.index]-self.rank
        contributions=self.weights/np.prod(denominators,axis=1)
        each=np.zeros(self.size+1)
        for column,denom in zip(self.index.T,denominators.T):
            each+=np.bincount(column,weights=contributions/denom,minlength=self.size+1)
        return float(sum(contributions)), -each[:-1]

    def solve(self, budget, floor=2):
        """Damped stationarity iteration, tangent lower bound, feasible integer ledger."""
        n=np.full(self.size,budget/self.size)
        for _ in range(100):
            value,gradient=self.value_gradient(n)
            direction=n*np.sqrt(-gradient)
            lower=0.; upper=budget/sum(direction)
            for _ in range(45):
                mid=(lower+upper)/2
                if np.maximum(floor,mid*direction).sum()>budget:
                    upper=mid
                else:
                    lower=mid
            nxt=np.maximum(floor,mid*direction)
            if np.max(np.abs(nxt-n))<1e-7: break
            n=(n+nxt)/2
        value, gradient=self.value_gradient(n)
        slack=budget-self.size*floor
        lower=value + float(gradient@(floor-n)) + slack*min(gradient)
        ledger=np.floor(n).astype(int)
        remaining=budget-int(ledger.sum())
        assert 0<=remaining<=self.size
        order=np.argsort(-(n-ledger),kind="stable")
        ledger[order[:remaining]]+=1
        assert sum(ledger)==budget and min(ledger)>=floor
        integer_value=self.value_gradient(ledger)[0]
        return ledger,dict(lower_bound=float(lower),feasible_value=integer_value,
                           relative_gap=float((integer_value-lower)/max(integer_value,1e-30)))


def load_records():
    path=RESULTS/"allocation-analysis/grouped-pilot.json"
    moment_path=RESULTS/"modular-moments.json"
    archive=json.loads(path.read_text())
    assert hashlib.sha256(moment_path.read_bytes()).hexdigest()==archive["moments_sha256"]
    doc=json.loads(moment_path.read_text())
    assert doc["case_id"]==DESIGN["case"]
    target_names=list(doc["edge"])
    groups=archive["groups"]; membership={}
    means=[]
    for g, group in enumerate(groups):
        vals=set()
        for m in group["members"]:
            nm=m["target"]; i=m["experiment"]
            membership[nm,i]=g
            vals.add(doc["edge"][nm]["experiments"][i]["mean"])
        assert len(vals)==1
        means.append(vals.pop())
    rows=[]; targets=[]; flat_products=[]; bias=[]
    for name in target_names:
        v=doc["edge"][name]; start=len(rows)
        rows.extend(membership[name,i] for i in range(len(v["experiments"])))
        terms=[(v["constant"],())]
        for c, ii in v["products"]:
            terms.append((c,tuple(membership[name,i] for i in ii)))
            flat_products.append((c**2/len(target_names),[i+start for i in ii]))
        targets.append(terms); bias.append(v["risk"]["bias"])
    return doc,archive,np.array(means),np.array(rows),targets,flat_products,np.array(bias)


def simulate():
    self_check()
    doc,archive,mu,gmap,targets,products,bias = load_records()
    G=len(mu); budget=DESIGN["budget"]; pilot=DESIGN["pilot"]
    pop=Population(targets,mu)
    base_bias=float(np.mean(bias*bias))
    degree=max(max(Counter(w).values(),default=0) for terms in targets for c,w in terms)
    def pooled(n):
        out=np.zeros(G,int);np.add.at(out,gmap,n);return out
    def mse(n):
        return base_bias+float(np.trace(pop.covariance(n))/len(targets))
    def disjoint_mse(n):
        x=mu[gmap]**2
        return base_bias+fsum(w*(prod(x[i]+(1-x[i])/n[i] for i in ii)-prod(x[i] for i in ii))
                              for w,ii in products)
    baseline={}
    n_by_policy=json.loads((RESULTS/"allocation-analysis/allocations.json").read_text())
    for rule in ("edge/coefficient","edge/minimax"):
        a=np.array([h for nm in doc["edge"] for h in n_by_policy[rule][nm]])
        n=pooled(a)
        assert sum(n)==budget
        baseline[rule]=dict(split=disjoint_mse(a),pooled=mse(n),class_shots=n.tolist())
    slopes=np.zeros((len(targets),G))
    for t,v in enumerate(targets):
        for c,word in v:
            for g in word: slopes[t,g]+=abs(c)
    uniform=apportioned(np.ones(G),budget); bounded=apportioned(np.sqrt(np.mean(slopes**2,axis=0)),budget)
    for name,n in [('uniform classes',uniform),('slope envelope',bounded)]:
        baseline[name]=dict(pooled=mse(n),class_shots=n.tolist())
    prior = LedgerObjective(targets,np.zeros(G),np.full(G,.5))
    clairvoyant = LedgerObjective(targets,mu,np.zeros(G))
    for label,obj in [('Jeffreys design, no pilots',prior),('known means, evaluation only',clairvoyant)]:
        ledger,cert=obj.solve(budget)
        baseline[label]=dict(pooled=mse(ledger),class_shots=ledger.tolist(),certificate=cert)
    oracle_gap=baseline['known means, evaluation only']['certificate']
    assert oracle_gap['lower_bound']<=oracle_gap['feasible_value']+1e-12
    assert abs(base_bias+oracle_gap['feasible_value']-baseline['known means, evaluation only']['pooled'])<1e-11
    n_pilot=np.full(G,pilot); w=pilot*G/budget
    vp=np.trace(pop.covariance(n_pilot))/len(targets)
    pilot_data=defaultdict(list)
    for seed in np.random.SeedSequence(DESIGN["seed"]).spawn(DESIGN["repetitions"]):
        rng=np.random.default_rng(seed);prob=(1+mu)/2
        pos=rng.binomial(4,prob)+rng.binomial(pilot-4,prob)
        pilot_means=(2*pos-pilot)/(pilot+1)
        cost=budget-G*pilot
        allocation=greedy_from_pilots(products,pos[gmap],pilot,cost,2)
        coefficients=derivative_coefficients(targets,pilot_means)
        exposure=np.array([np.mean(coefficients.get((g,),np.zeros(len(targets)))**2) for g in range(G)])
        from_slope=apportioned(np.sqrt((1-pilot_means**2)*exposure),cost,minimum=max(2,degree))
        uncertainty=(1-pilot_means**2)/(pilot+2)
        posterior=LedgerObjective(targets,pilot_means,uncertainty)
        bayes,cert=posterior.solve(cost)
        pilot_data['split reference'].append(disjoint_mse(allocation))
        for name,n in [('pooled adaptive rows',pooled(allocation)),('pooled adaptive derivative',from_slope),('posterior objective',bayes)]:
            assert sum(n)+pilot*G==budget
            main=mse(n);pilot_data[name].append(main)
            # Conditional main variance varies with the pilot. The pilot polynomial
            # has a known unconditional variance and zero covariance with the main.
            pilot_data[name+' and pilot'].append(base_bias+w**2*vp+(1-w)**2*(main-base_bias))
    def stat(rows):
        return dict(mean_mse=float(np.mean(rows)),mc_se=float(np.std(rows,ddof=1)/sqrt(len(rows))))
    assert np.isclose(stat(pilot_data['split reference'])['mean_mse'],archive['variants']['8']['mean_mse'])
    return dict(design=DESIGN,classes=G,rows=len(gmap),max_multiplicity=degree,
                squared_bias=base_bias,root_risks_direct={k:sqrt(np.mean([r['mse'] for r in v.values()]))
                for k,v in doc['grouped'].items() if k in ('shared','split_on_common_layout')},
                direct_setting_mse=np.mean([r["risk"]["mse"] for r in doc["starter"].values()]),
                pilot_weight=w,pilot_variance=vp,baseline=baseline, adaptive={k:stat(v) for k,v in pilot_data.items()})


if __name__=="__main__":
    output=Path(__file__).with_name("c2-results.json")
    result=simulate()
    output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    for key, value in result['baseline'].items(): print(key, {k:v for k,v in value.items() if k!='class_shots'})
    print(result["adaptive"])
