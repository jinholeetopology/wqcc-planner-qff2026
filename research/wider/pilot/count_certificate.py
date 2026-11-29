"""Exact integer lower envelope for the risk table interpreted as finite decimals."""
from decimal import Decimal
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent


def places(x):
    return max(0,-x.as_tuple().exponent)


def certify(rows):
    gated=[r for r in rows if r['route']=='query']
    assert all(r['paid']==r['graph'] for r in rows if r['route']!='query')
    m=gated[0]['pilot_shots']
    assert all(r['pilot_shots']==m for r in gated)
    p_scale=10**max(places(r['direct_mean'][0]) for r in gated)
    risk_scale=10**max(places(r[k]) for r in gated for k in ('direct_main','cut_main','graph'))
    den_p=2*p_scale
    total_d=[0]*(m+1)
    total_c=[0]*(m+1)
    base=0
    for r in gated:
        a=p_scale+int(r['direct_mean'][0]*p_scale)
        b=den_p-a
        assert Decimal(a-p_scale)/p_scale==r['direct_mean'][0]
        assert 0<a<den_p
        d,c,g=[int(r[k]*risk_scale) for k in ('direct_main','cut_main','graph')]
        assert all(Decimal(i)/risk_scale==r[k] for i,k in zip((d,c,g),('direct_main','cut_main','graph'),strict=True))
        base+=g
        likelihood=b**m
        total_weight=0
        for j in range(m+1):
            total_d[j]+=likelihood*d
            total_c[j]+=likelihood*c
            total_weight+=likelihood
            if j<m:
                likelihood,remainder=divmod(likelihood*(m-j)*a,(j+1)*b)
                assert remainder==0
        assert total_weight==den_p**m
    gap_num=sum(map(min,zip(total_d,total_c)))-base*den_p**m
    gap_den=len(rows)*risk_scale*den_p**m
    lo,remainder=divmod(gap_num*10**12,gap_den)
    return dict(lower_trillionths=lo,upper_trillionths=lo+int(remainder!=0),direct_counts=[i for i in range(m+1) if total_d[i]<total_c[i]],
                input='Exact decimal risks and endpoint means in holdout.json; same count rule across queried seeds.')


if __name__=='__main__':
    rows=json.loads((HERE/'holdout.json').read_text(),parse_float=Decimal)['cases']
    out={str(w):certify([r for r in rows if r['width']==w]) for w in (6,8)}
    floating=json.loads((HERE/'count-ceiling.json').read_text())
    for w,v in out.items():
        score=floating[w]['count_only']['best_minus_graph']*10**12
        assert v['lower_trillionths']<=score<=v['upper_trillionths']
    (HERE/'count-certificate.json').write_text(json.dumps(out,indent=2)+'\n')
    for w,v in out.items():print(w,v['lower_trillionths'],v['upper_trillionths'])
