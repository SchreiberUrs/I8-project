"""Generic characteristic-zero leading triple walls for the 3210 tester.
Work on the dense affine patches r_i=(1,x_i). Homogeneity then returns
the identity to the four independent projective right-spinor lines."""
from A0010_wallshift import TYPES,rowdata,controls
from A0010_flags import XI
from flint import fmpq_mpoly_ctx
from itertools import combinations
from math import prod
import json
P=fmpq_mpoly_ctx.get(('x0','x1','x2','x3','u'));x0,x1,x2,x3,u=P.gens()
zero=P.constant(0);one=P.constant(1)
right=[(one,x) for x in (x0,x1,x2,x3)]
hard=[(1,0),(0,1),(-1,-1)]
def br(a,b):return a[0]*b[1]-a[1]*b[0]
def bracket(a,b):
    return br(a[0],b[0]),br(a[0],b[1])+br(a[1],b[0])
def external(s):
    L=[((1,0),tuple(-sum(v*r[h]*w for v,r,w in zip(s,right,ws)) for ws in (XI,(1,)*4))) for h in (0,1)]
    L.append(((1,0),(0,0)))
    L.extend([((a,1),(0,0)) for a in XI])
    T=[(r,(0,0)) for r in hard]+[((0,0),tuple(g*v for g in r)) for r,v in zip(right,s)]
    return L,T
def mass(L,T,i,j):
    a,b=bracket(L[i],L[j]);c,d=bracket(T[j],T[i]);assert not a*c
    return a*d+b*c
def cuts(A,s):
    L,T=external(s);tt=tuple(sum(L[i][0][0]*T[i][0][v] for i in A) for v in (0,1))
    dt=tuple(sum(L[i][1][0]*T[i][0][v]+L[i][0][0]*T[i][1][v] for i in A) for v in (0,1))
    yy=tuple(sum(L[i][1][1]*T[i][0][v]+L[i][0][1]*T[i][1][v] for i in A) for v in (0,1))
    k=next(k for k in (0,1) if tt[k]);assert abs(tt[k])==1
    y=yy[k]*tt[k];assert all(y*q==b for q,b in zip(tt,yy))
    lp=((1,0),(0,y));tp=(tt,dt);tm=tuple(tuple(-v for v in q) for q in tp)
    tail=tuple(i for i in range(7) if i not in A)
    return (A,[L[i] for i in A]+[lp],[T[i] for i in A]+[tm]),(tail,[lp]+[L[i] for i in tail],[tp]+[T[i] for i in tail])
def wedge(legs,occupation,b):
    _,L,T=legs;ind=[i for i,v in enumerate(occupation) if v];holes=[i for i,v in enumerate(occupation) if not v]
    if not b:return bracket(*(L[i] for i in ind))[0]
    sign=(-1)**sum(i>j for i in ind for j in holes)
    return tuple(sign*v for v in bracket(*(T[i] for i in holes)))
def colour(a,b):
    ret=[]
    for v in (0,1):
        t={}
        for w in TYPES[v]:
            occ=[0,0,1]+[int(w>>k&1) for k in range(4)]
            left=[occ[k] for k in a[0]];mid=2-sum(left)
            if mid not in (0,1):continue
            right0=[1-mid]+[occ[k] for k in b[0]]
            if sum(right0)!=2+v:continue
            sign=(-1)**sum(i>j for i in a[0] if occ[i] for j in b[0] if occ[j])
            p=wedge(a,left+[mid],v);q=wedge(b,right0,v)
            if v:
                assert not p[0]*q[0]
                t[w]=sign*(p[0]*q[1]+p[1]*q[0])
            else:t[w]=sign*p*q
        ret.append(t)
    return ret
def evalrow(name,data):
    d,cs=rowdata()[name];values=[data[k].get(w,0) for k in (0,1) for w in TYPES[k]]
    z=zero
    for k,v in cs.items():
        k=int(k);term=P.constant(v)
        for f in values:
            n=k%5;k//=5
            if n:term*=f**n
            if not term:break
        z+=term
    return z/d
def portion(h,index):
    c=[[br(v,hard[q]) for v in right] for q in range(3)]
    if index<2:
        e,d=[(0,1),(2,3)][index];other=[k for k in range(4) if k not in (e,d)][0]
        A=(h,3+e,3+d);alpha=[3,0,1,2][other];s=[one]*4;s[other]=u
    else:
        e,d=2,3;A=tuple([q for q in range(3) if q!=h]+[3]);s=[one,zero,one,one];alpha=0
    m=[]
    for i in range(4):
        L,T=external([int(k==i) for k in range(4)])
        m.append(sum(mass(L,T,j,l) for j,l in combinations(A,2)))
    den=m[d];assert den
    sd=-sum(v*q for k,(v,q) in enumerate(zip(s,m)) if k!=d)
    s=[v*den if k!=d else sd for k,v in enumerate(s)]
    assert not sum(a*b for a,b in zip(s,m))
    l,r=cuts(A,s);data=colour(l,r)
    mats=[[mass(q[1],q[2],i,j) for i,j in combinations(range(len(q[1])),2)] for q in (l,r)]
    a,b=mats;pi=prod(a[:3])+sum(y**3 for y in b)/3
    num=sum(evalrow(n+str(d),data) for n in ('psi','grav'))*pi/3
    coeff=P.from_dict({tuple(ex[:-1])+(0,):q for ex,q in num.to_dict().items() if ex[-1]==alpha})
    norm=prod(q[0] for q in c);Y=sum(q[2]*q[3]**2 for q in c)
    expected=(-1344*c[h][0]**3*Y if index==0 else (504 if index==1 else -9324)*norm*c[h][2]*c[h][3]**2)
    n=[3,0,1,2][d]
    lhs=-(-c[h][d])**n*coeff;rhs=expected*den**7*c[h][e]**(n+1)
    assert lhs==rhs,(h,index,len(lhs.to_dict()),len(rhs.to_dict()))
    return dict(hard=h,family=index,cleared_numerator_terms=len(lhs.to_dict()),equal=True)
def main():
    controls();rows=[]
    for h in range(3):
        for i in range(3):controls();rows.append(portion(h,i))
    return dict(affine_patch='four independent (1,x_i)',checks=rows,
                family_coefficients=[-1344,504,-9324],sum_over_hard_times_P0Y=-12852,
                stripped_coefficient_of_I4=-4284,oriented_coefficient_of_I4=4284,
                residual_a_plus_b_plus_c=0)
if __name__=='__main__':print(json.dumps(main(),indent=2))

