"""Exact one-classical-side propagator remainders for the D9 ordinary cuts.

At a simple null cut the conserved opposite daughter supplies one closed
current. The unrestricted counterterm daughter is paired with the physical
screen part and the displayed free gauge variation. D=11 throughout.
"""
from fractions import Fraction as Q
from itertools import combinations,combinations_with_replacement
from pathlib import Path
from functools import cache
import json
from A0012_top_waves import G,gslash,sparse,acc
from A0012_nine_plane import (TRACK,R,add,scale,project,hdata,duals,momenta,slopes,
                              roots,mass,sumat,qmatrix,dot)
from flint import fmpq_mat

def coeff(v,i):return v.get(i,0)
def sdot(x,y):return sum(a*y.get(G['dual'](i),0) for i,a in x.items())
def combine(*terms):
    d={}
    for c,v in terms:
        for j,w in v.items():acc(d,j,c*w)
    return d
def V(i):return {i:1}
def matrix(rows,width):
    return qmatrix([[v.get(j,0) for j in range(width)] for v in rows])
def wedge(x,y):
    out={}
    for a,b in x.items():
        for m,v in y.items():
            w=G['wedge'](a,m)
            if w:acc(out,w[0],b*v*w[1])
    return out
def blade(*vectors):
    out={0:1}
    for v in vectors:out=wedge(out,{1<<i:c for i,c in v.items()})
    return out
def interior(v,C):
    out={}
    for i,x in v.items():
        for j,c in G['formcontract'](C,G['dual'](i)).items():acc(out,j,x*c)
    return out
def sym(a,b):
    return {(i,j):(a.get(i,0)*b.get(j,0)+a.get(j,0)*b.get(i,0))/Q(2)
           for i,j in combinations_with_replacement(range(11),2) if a.get(i,0)*b.get(j,0)+a.get(j,0)*b.get(i,0)}
def sympair(v,T):
    return {i:q for i in range(11) if (q:=sum(c*T.get(tuple(sorted((G['dual'](j),i))),0) for j,c in v.items()))}
def trace(T):
    return sum(T.get(tuple(sorted((i,G['dual'](i)))),0) for i in range(11))
def rspin(v,psi):
    return combine(*[(z,{k:w for (j,k),w in psi.items() if j==G['dual'](i)}) for i,z in v.items()])
def rtrace(psi):
    return combine(*[(1,G['gamma'](i,{k:w for (j,k),w in psi.items() if j==i})) for i in range(11)])
def lspin(v,s):
    return {(i,j):c*q for i,c in v.items() for j,q in s.items() if c*q}
def gamma_vec(s):
    return {(i,m):v for i in range(11) for m,v in G['gamma'](G['dual'](i),s).items()}
def hat(p,J):
    gamma=rtrace(J);t=combine((1,J),(-Q(1,9),gamma_vec(gamma)))
    v={(i,m):q for i in range(11) for m,q in gslash(p,{k:c for (a,k),c in t.items() if a==i}).items()}
    return combine((1,v),(-Q(1,9),gamma_vec(rtrace(v))))
def normal(cuts,h0,H):
    for t in range(1,4000):
        a=(1,t,t*t,t**3)
        if all(dot(a,project(sumat(h,I))) for h in (h0,H) for I in cuts):
            return a+(-dot(a,R[:4]),)
    raise ArithmeticError('no common screen reference')
def expand(q):
    return sparse(add(tuple(q[:4])+(0,)+(0,)*6,scale(q[4],R+(0,)*4+(1,0)),
                      (0,)*5+tuple(q[5:])+(-dot(q[5:],R[:4]),0)))
def cut_frames():
    h0,v,cuts=hdata();H=[add(h,d) for h,d in zip(h0,v)]
    z=json.loads((TRACK/'work/A0012-nine-plane.json').read_bytes())
    abc=duals(H,z['pivots'],z['free_coordinates']);sl=slopes(H,abc,cuts)
    n=normal(cuts,h0,H);N={i+5:c for i,c in enumerate(n) if c}
    sample=[];count=0
    # n is independent of both dual displacements and the common boost.
    for r in range(1,12):
        rr=roots(sl,r*r)
        for i,I in enumerate(cuts):
            # Construct the root's internal wave directly from its subset data.
            h=sumat(H,I);a,b,c=(sumat(v,I) for v in abc)
            p=expand((*project(h),r*h[4],*add(a,scale(rr[i],b),scale(r*r,c))))
            k=sdot(p,N);nn=combine((1/k,N))
            assert k==dot(n,h) and not sdot(p,p) and not sdot(nn,nn) and sdot(p,nn)==1
            count+=1
            if r==1 and i in (0,45,165,375):sample.append((p,nn))
    return n,count,sample
def components(p,n):
    def screen(x):return combine((1,x),(-sdot(n,x),p),(-sdot(p,x),n))
    s=[screen(V(i)) for i in range(11)]
    rr,rank=matrix(s,11).transpose().rref();assert rank==9
    piv=[next(j for j in range(11) if rr[i,j]) for i in range(9)]
    e=[s[i] for i in piv]
    closed=e+[p]
    forms=[];gravitons=[];rs=[]
    fg=[];gg=[];rg=[]
    masks=[sum(1<<a for a in I) for I in combinations(range(11),3)]
    symindices=list(combinations_with_replacement(range(11),2))
    eta={tuple(sorted((i,G['dual'](i)))):1 for i in range(11)}
    etaH=combine((1,eta),(-2,sym(p,n)))
    for u,v,w in combinations(closed,3):
        C=blade(u,v,w);assert not interior(p,C)
        U=interior(n,C);rem=blade(p)
        phys=combine((1,C),(-1,wedge(rem,U)))
        assert not interior(n,phys) and not interior(p,phys)
        forms.append([phys.get(k,0) for k in masks]);fg.append([wedge(rem,U).get(k,0) for k in masks])
    for u,v in combinations_with_replacement(closed,2):
        T=sym(u,v);assert not sympair(p,T)
        t=trace(T);h=combine((1,T),(-t/9,eta))
        TT=combine((1,sym(screen(u),screen(v))),(-t/9,etaH))
        # Recover v from h-TT = p tensor v + v tensor p.
        diff=combine((1,h),(-1,TT));co=sympair(n,diff)
        unit=combine((1,co),(-sdot(n,co)/2,p))
        assert diff==combine((2,sym(p,unit))) and not sympair(n,TT) and not sympair(p,TT) and not trace(TT)
        gravitons.append([TT.get(k,0) for k in symindices]);gg.append([unit.get(i,0) for i in range(11)])
    for v in closed:
        for b in range(32):
            J=lspin(v,{b:1});assert not rspin(p,J)
            z=hat(p,J);u=rspin(n,z);psi=combine((1,z),(-1,lspin(p,u)))
            assert not gslash(p,u) and not rspin(p,psi) and not rspin(n,psi) and not rtrace(psi)
            rs.append([psi.get((a,k),0) for a in range(11) for k in range(32)])
            rg.append([u.get(k,0) for k in range(32)])
    ranks=[qmatrix(v).rank() for v in (forms,fg,gravitons,gg,rs,rg)]
    assert ranks==[84,36,44,11,128,16],ranks
    return list(map(int,ranks))
if __name__=="__main__":
    n,count,examples=cut_frames();ranks=components(*examples[0])
    print(json.dumps(dict(common_null_covector=list(n),regular_cut_recoil_pairs=count,sampled_root=0,
        full_rational_columns=[120,55,320],physical_and_gauge_by_species=ranks,
        physical_sum=sum(ranks[::2]),free_gauge_remainder_sum=sum(ranks[1::2]),
        assumptions='one closed classical daughter, simple de Donder/form/RS numerator, full 11D kinetic state pairing'),indent=2))

