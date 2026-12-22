"""A single regular affine simultaneous-soft chart trades a 5..9-wave read for ten-wave reads."""
from fractions import Fraction as Q
from itertools import combinations,permutations
from math import prod
from pathlib import Path
from random import Random
from time import process_time
import argparse
import json
from B15_soft_trade import nvec,plus,scale,dot,regular

ROOT=Path(__file__).resolve().parent


def solve3(A,b):
    # A free rational coordinate is set to zero. Skip the chart if its three pivots degenerate.
    M=[list(row[:3])+[v] for row,v in zip(A,b)]
    for i in range(3):
        k=next((j for j in range(i,3) if M[j][i]),None)
        if k is None:return None
        M[i],M[k]=M[k],M[i]
        a=M[i][i];M[i]=[x/a for x in M[i]]
        for j in range(3):
            if j!=i:
                a=M[j][i];M[j]=[x-a*y for x,y in zip(M[j],M[i])]
    return tuple([row[3] for row in M]+[Q(0)]*5)


def root_key(a,b,c):
    coeff=[a,b,c]
    while coeff and not coeff[0]:coeff=coeff[1:]
    while coeff and not coeff[-1]:coeff.pop()
    if len(coeff)<=1:return None
    return tuple(x/coeff[-1] for x in coeff)


def fixture(r):
    m=10-r;rng=Random(151501+r)
    Y=[Q(0)]*8
    for trial in range(1000):
        P=[nvec(rng) for _ in range(m-2)];w=nvec(rng)
        K=scale(-1,plus(*P))
        if not dot(K,w):continue
        a=scale(dot(K,K)/(2*dot(K,w)),w);P.extend([a,plus(K,scale(-1,a))])
        if not regular(P):continue
        q=[nvec(rng) for _ in range(r)]
        if any(not dot(k,p) for k in q for p in P):continue
        Qsum=plus(*q);p1,p2=P[:2]
        v=solve3([p1[4:],p2[4:],Qsum[4:]],[Q(0),-dot(p2,Qsum),-dot(Qsum,Qsum)/2])
        if v is None:continue
        w=scale(-1,plus(v,Qsum))
        assert dot(v,v)==dot(w,w)==dot(v,p1)==dot(w,p2)==0
        shifts=[v,w]+[Y]*(m-2)+q
        constants=P+[Y]*r
        assert not any(plus(*shifts)) and not any(plus(*constants))
        eik=[]
        for k in q:
            z=nvec(rng);e=tuple(list(z[:4])+[-sum(z[j]*k[j+4] for j in (1,2,3))]+list(k[5:]))
            assert dot(e,e)==dot(e,k)==0
            eik.append(sum(dot(e,p)**2/(2*dot(p,k)) for p in P))
        if not all(eik):continue
        polys=[]
        for size in range(2,9):
            # unique by complementary split; fixed final label omitted
            for ii in combinations(range(9),size):
                b=plus(*(constants[i] for i in ii));c=plus(*(shifts[i] for i in ii))
                polys.append((dot(b,b),2*dot(b,c),dot(c,c)))
        assert len(polys)==501
        if any(not any(p) for p in polys):continue
        # All distinct pure-soft and mixed directions are regular at the selected ordinary point.
        z=next((Q(i,1031) for i in range(1,1032) if all(a+t*Q(i,1031)+s*Q(i,1031)**2 for a,t,s in polys)),None)
        assert z
        keys={k for a,b,c in polys if (k:=root_key(a,b,c)) is not None}
        gross=sum(2 if c else 1 if b else 0 for a,b,c in polys)
        forced=sum((2 if not b else 1) for a,b,c in polys if not a)
        # Sum over all external-leg orderings produces the product of independent soft poles.
        xx=next(([dot(p,k) for k in q] for p in P if all(sum(dot(p,k) for k in seq)
                 for d in range(1,r+1) for seq in combinations(q,d))),None)
        if xx is None:continue
        shuffle=sum(1/prod(sum(y[:i]) for i in range(1,r+1)) for y in permutations(xx))
        assert shuffle==1/prod(xx)
        roots=sum(len(k)-1 for k in keys)
        return {'hard_count':m,'soft_count':r,'rational_trial':trial,'all_channel_polynomials':len(polys),
                'regular_site':str(z),'distinct_nonzero_pole_degree_upper_for_this_chart':roots,
                'gross_channel_degree':gross,'forced_soft_zero_multiplicity':forced,
                'product_eikonal_factor':str(prod(eik)),'ordered_external_attachment_identity':str(shuffle)}
    raise RuntimeError('no regular affine fixture')


def certificate():
    t=process_time();rows=[]
    for r in range(1,6):
        m=10-r;row=fixture(r)
        unshift=m-2
        constant=2**unshift-unshift-1
        at_most_linear=(r+2)*(2**unshift-1)
        gross=2*(501-constant)-at_most_linear
        force=2*(2**r-r-1)+m*(2**r-1)
        # The closed angular density has an ordinary representative starting at five.
        # A ten-leg tree has <=5 other vertices, with <=2 derivatives per vertex
        # and numerator degree <=3 per gauge-fixed edge. Hard external states are constant.
        common_degree=gross-force+r
        sites=common_degree+45+1
        assert row['gross_channel_degree']<=gross and row['forced_soft_zero_multiplicity']>=force
        assert row['distinct_nonzero_pole_degree_upper_for_this_chart']+r<=common_degree
        row.update(uniform_gross_degree_bound=gross,uniform_forced_origin_zeros=force,
                   uniform_cleared_denominator_degree=common_degree,ordinary_ten_wave_nodes_per_lower=sites)
        rows.append(row)
    N=1159760713675;prefix=6658479691;upper=25635456
    one=rows[0]['ordinary_ten_wave_nodes_per_lower'];mixed=max(r['ordinary_ten_wave_nodes_per_lower'] for r in rows[1:])
    coarse=upper+one*N+(mixed-one)*prefix
    assert one==419 and mixed==828
    return {'by_soft_multiplicity':rows,'A19_all_lower_upper_bound':N,'A19_through_eight_bound':prefix,
            'A19_existing_upper':upper,'upper_only_portfolio_ceiling':coarse,'required_lower_products':0,
            'CPU_seconds':round(process_time()-t,4)}


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');a=p.parse_args()
    z=certificate();path=ROOT/'B15-multisoft.json'
    if a.verify:
        old=json.loads(path.read_bytes())
        assert {k:v for k,v in old.items() if k!='CPU_seconds'}=={k:v for k,v in z.items() if k!='CPU_seconds'}
        print('All ten-wave soft charts and five interpolation bounds verified.',flush=True)
    else:
        path.write_bytes((json.dumps(z,sort_keys=True,indent=2)+'\n').encode());print(json.dumps(z),flush=True)
