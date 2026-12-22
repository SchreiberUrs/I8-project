"""Independent exact projections: differential jets, PBW top coefficient,
both invariant external-pair tensors, contracted topologies and forests.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations,permutations,product
from math import prod
from random import Random
import json
import numpy as np
from E0003_contact import AX,SIG,PAIRS
from E0004_barred import parity
from E0005_external import kinematics
from E0005_jets import JetFrame,mat,C,FIVE
from E0005_planar import expand_shared
from E0005_sectors import Planar,ROWS
from E0005_symbols import cross,skewpoly,wedge
from E0005_units import fields,weight


def jets(f):
    seen=[]
    for v in [f.l,next(v for v in f.N1.values() if v.any()),
              next(row for b in f.B2.values() for row in b if row.any())]:
        e=[]
        phi=[]
        for l in (f.l+v,f.l-v):
            e.append(sum(2*int(f.mbd[i,j])*int(l@C@mat((i,j))@l) for i,j in PAIRS if f.mbd[i,j]))
            phi.append({ix:int(l@C@mat(ix)@l) for ix in FIVE})
        de=(e[0]-e[1])//2
        assert de==int(f.deta@v)
        for s in (0,4,7,14):
            vals=[]
            for ph in phi:
                data=defaultdict(int)
                for (tri,ix),c in f.three[s].items(): data[tri]+=int(c)*ph[ix]
                a,_=fields(data)
                vals.append(f.J@a@f.J.T)
            exact=(f.eta*(vals[0]-vals[1])-4*de*f.Aunit*f.qdd[s])*(f.dscale//(f.eta*f.Aunit))
            assert np.array_equal(exact,2*(f.dAn[s]@v))
        seen.append(dict(eta_direction=de,nonzero_spinor_coordinates=int(np.count_nonzero(v))))
    return seen


def pbw(f):
    rng=Random(551)
    m=5
    transform=np.asarray([[rng.randrange(-2,3) for _ in range(m)] for _ in range(32)],dtype=np.int64)
    A=[transform.T@f.A[i]@transform for i in (0,7,14)]
    g=transform.T@f.cg[0]@transform
    def D(i,p):
        out=defaultdict(F)
        for mask,x in p.items():
            bit=1<<i
            if not mask&bit: out[mask|bit]+=cross(bit,mask)*x
            for j in range(m):
                if mask>>j&1 and g[i,j]:
                    sg=(-1)**(mask&((1<<j)-1)).bit_count()
                    out[mask^(1<<j)]+=sg*F(int(g[i,j]),2)*x
        return {k:v for k,v in out.items() if v}
    def X(a,p):
        out=defaultdict(F)
        for i in range(m):
            for j in range(m):
                if a[i,j]:
                    for mask,x in D(i,D(j,p)).items(): out[mask]+=int(a[i,j])*x
        return {k:v for k,v in out.items() if v}
    lhs=defaultdict(F)
    for i,j,k in permutations(range(3)):
        for mask,x in X(A[i],X(A[j],X(A[k],{0:1}))).items():
            if mask.bit_count()==4: lhs[mask]+=parity((i,j,k))*x
    rhs=defaultdict(int)
    for i,j,k in ((0,1,2),(1,2,0),(2,0,1)):
        comm=2*(A[i]@g@A[j]-A[j]@g@A[i])
        for mask,x in wedge(skewpoly(A[k],shift=0),skewpoly(comm,shift=0)).items():
            rhs[mask]+=x
    assert dict(lhs)==dict(rhs) and any(lhs.values())
    return {str(m):str(x) for m,x in lhs.items() if x}


def contact_forest():
    # On the rotational scalar projection 2 k.l=c-a-b. The contracted
    # topologies keep their field factors and common routing separately.
    a,b,kl=F(5),F(10),F(3);c=a+b+2*kl
    contributions=[F(1,2*a**3*b**3),-F(1,2*a*a*b**3*c),-F(1,2*a**3*b*b*c)]
    assert all(contributions) and sum(contributions)==kl/(a**3*b**3*c)
    # A zero-centered Taylor forest with s compulsory external momenta:
    # T_d (z^s F) = z^s T_(d-s)F. Test all degrees with a spectator momentum
    # counted as part of the subgraph's external variables.
    poly={(i,j):(-1)**j*(2*i+j+1) for i,j in product(range(5),range(4))}
    count=0
    for s,d in product(range(5),range(10)):
        left={(i+s,j):c for (i,j),c in poly.items() if i+j+s<=d}
        right={(i+s,j):c for (i,j),c in poly.items() if i+j<=d-s}
        assert left==right
        count+=1
    return dict(contact_terms=list(map(str,contributions)),sum=str(sum(contributions)),forest_checks=count)


def secant(f):
    calc=Planar(f)
    groups={(u,v):{r:[0,0,0] for r in ROWS} for u,v in product(range(3),repeat=2)}
    for k in AX:
        for (u,v),table in groups.items():
            vals=calc.for_axis(k,u,v)
            for r,row in vals.items():
                for c,x in enumerate(row): table[r][c]+=x
        calc.local.cache_clear()
    base=groups[2,0]
    # After metric contraction there is one SL2-invariant tensor in
    # Sym^2(U) tensor Sym^2(U). Compute all nine coordinates directly.
    for (u,v),table in groups.items():
        scalar=1 if (u,v) in [(0,2),(2,0)] else F(-1,2) if (u,v)==(1,1) else 0
        assert all(table[r][c]==scalar*base[r][c] for r in ROWS for c in range(3))
    normalized={r:F(base[r][1])*weight(r,f.dscale) for r in ROWS}
    assert all(normalized.values()) and all(x[0]==x[2]==0 for x in base.values())
    P=kinematics()
    cols=[[sum(F(int(f.mb[a,i])*SIG[i],f.eta)*v[i] for i in AX) for a in (3,4)] for v in P]
    def bracket(i,j,p=cols): return p[i][0]*p[j][1]-p[i][1]*p[j][0]
    def get(pi):
        a,b,c,d=pi
        return (bracket(a,c)*bracket(b,d)+bracket(a,d)*bracket(b,c))/2
    physical=get((0,1,2,3))
    # The E5 external control uses t=2 while this tensor frame uses t=1.
    # Each external R0 coefficient doubles. Four factors give sixteen.
    assert physical==F(625,65536) and physical/16==F(625,1048576)
    contributions=[parity(pi)*get(pi) for pi in permutations(range(4))]
    assert sum(contributions)==0 and all(contributions)
    return dict(spanning_tensor="all nine Sym2 x Sym2 components after covariance projection",
                canonical_tagged_12={r:str(x) for r,x in normalized.items()},
                common_labeled_12=str(sum(normalized.values())),normalization="six M factors, external R0 and determinant-line units stripped; {q,b0}=k.S.k/2",
                normalized_to_kSk_12=str(2**7*sum(normalized.values())),
                physical_label_polynomial=str(physical),physical_24_attachment_sum=str(sum(contributions)),
                all_24_terms_nonzero=True,canonical_coeff_with_physical_socket_coordinates=str(physical*sum(normalized.values())))


if __name__=="__main__":
    f=JetFrame()
    print(json.dumps(dict(lambda_jets=jets(f),direct_three_factor_Clifford=pbw(f),
                          contact_forest=contact_forest(),spacetime_angular=secant(f)),indent=2))
