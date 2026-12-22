"""A finite upper bound on the rank of the absolute binary nuisance modulo boundaries.

Count Spin(8) contact components with four prescribed physical gravitons and at most
two unrestricted tensor slots, all conserved momenta null on an eight-plane.
"""
from itertools import combinations
from math import comb
from pathlib import Path
from time import process_time
import argparse
import json
from B14_primary_spin import N, ONE, add, shift, wedge, combine, mul, symdegree, interrupted


def points():
    remaining=set(combinations(range((N+1)//2),4))
    result=[]
    for x in sorted(remaining.copy()):
        if x not in remaining:
            continue
        orbit={tuple(sorted(min(k*j%N,-k*j%N) for j in x)) for k in range(1,(N+1)//2)}
        assert orbit<=remaining
        remaining-=orbit
        result.append((x,len(orbit)*(1 if 0 in x else 2)))
    assert not remaining
    return result


def single(x):
    tangent=[s*j for j in x for s in (1,-1)]
    V=tangent+[0,0,0]
    v=wedge(V,1)
    B=combine((1,mul(v,v)),(-1,wedge(V,2)),(1,wedge(V,3)))
    S=add(ONE,ONE)
    for j in x:
        z=j*pow(2,-1,N)%N
        S=add(shift(S,z),shift(S,-z))
    F=mul(v,S)
    assert (sum(B),sum(F))==(231,352)
    weyl=ONE.copy()
    for i,a in enumerate(x):
        for b in x[:i]:
            for alpha in (a+b,a-b):
                weyl=[2*u-v-w for u,v,w in zip(weyl,shift(weyl,alpha),shift(weyl,-alpha))]
    def wt(ch):
        return [sum(v*weyl[(-i-j)%N] for j,v in enumerate(ch)) for i in range(N)]
    def apply(row,ch):
        return sum(a*b for a,b in zip(row,ch))
    scalar=wt(ONE)
    counts=[]
    for m in (4,5,6):
        hs=symdegree(tangent*(m-1),14)
        def null(d):
            return combine(*[((-1)**a*comb(m,a),hs[d-2*a]) for a in range(min(m,d//2)+1)])
        bos=ONE if m==4 else B if m==5 else mul(B,B)
        even=apply(wt(bos),null(14))
        odd=apply(wt(mul(F,F)),null(13)) if m==6 else 0
        counts.append([apply(scalar,null(14)),even,odd])
        if m==4:
            low=apply(scalar,null(8))
    return low,counts


def certificate():
    t=process_time()
    den=(N-1)*N**3
    total=[[0]*3 for _ in range(3)]
    low=0
    for x,k in points():
        if interrupted():raise RuntimeError('STOP or PAUSE')
        r,counts=single(x)
        low+=k*r
        total=[[a+k*b for a,b in zip(left,right)] for left,right in zip(total,counts)]
    assert low==5*den
    assert all(a>=0 and a%den==0 for row in total for a in row)
    rows=[[a//den for a in row] for row in total]
    assert [row[0] for row in rows]==[comb(m*(m-3)//2+6,7) for m in (4,5,6)]
    # A bracket through arity eleven uses parent jets no higher than thirteen,
    # allowing even a zero-valence term in this intentionally redundant estimate.
    max_parent=13
    dim6=(max_parent-4+1)*low//den
    dim12=sum((max_parent-m+1)*(z[1]+z[2]) for m,z in zip((4,5,6),rows))
    return {'cyclic_order':N,'Weyl_Galois_orbits':len(points()),'parent_jet_cutoff':max_parent,
            'four_point_weight6_component_ceiling':low//den,
            'weight12_arity_4_5_6_counts_scalar_control_BB_FF':rows,
            'finite_weight6_parent_ceiling':dim6,'finite_weight12_parent_ceiling':dim12,
            'rank_ceiling_for_binary_nuisance_modulo_ambient_boundaries':dim6*dim12,
            'CPU_seconds':round(process_time()-t,4)}


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--verify',action='store_true')
    args=parser.parse_args()
    z=certificate()
    p=Path(__file__).resolve().with_name('B14-binary-parents.json')
    if args.verify:
        old=json.loads(p.read_bytes())
        assert {k:v for k,v in z.items() if k!='CPU_seconds'}=={k:v for k,v in old.items() if k!='CPU_seconds'}
        print('Binary parent cyclic counts reproduced.',z['CPU_seconds'],flush=True)
    else:
        p.write_bytes((json.dumps(z,indent=2,sort_keys=True)+'\n').encode())
        print(json.dumps(z),flush=True)
