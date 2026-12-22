"""Restrict edge-local Ward equations to the forty exact global null directions."""
from fractions import Fraction as Q
from itertools import combinations
from math import lcm
from pathlib import Path
from hashlib import sha256
import bottom_ward_rank as bw
import cut_ward_rank as cut

HERE=Path(__file__).resolve().parent
PIN="d134d8916a623e0c30ff8fea2fb3028be7c0703742bce0761e3a7547157f3cc8"


def kernel():
    _,parts=bw.ranks(bw.incidence())
    coeff={}
    for j,(nodes,piv) in enumerate(parts):
        free=sorted(nodes-piv.keys())
        z={k:tuple(Q(int(i==t)) for i in range(4)) for t,k in enumerate(free)}
        for k in reversed(sorted(piv)):
            r=piv[k]
            z[k]=tuple(-Q(sum(q*z[n][i] for n,q in r.items() if n!=k),r[k]) for i in range(4))
        for k,values in z.items():
            coeff[k]={4*j+i:q for i,q in enumerate(values) if q}
    return coeff


def row(A,legs,eta,coeff):
    z={}
    for i in legs:
        for (_,w),a in cut.variation(A,i,eta).items():
            col=(i,A[:i]+(w,)+A[i+1:])
            for j,c in coeff.get(col,{}).items():
                z[j]=z.get(j,0)+a*c
    z={i:c for i,c in z.items() if c}
    den=lcm(*(v.denominator for v in z.values()))
    return {i:int(v*den) for i,v in z.items()}


def add(z,pivs):
    while z:
        j=min(z)
        if j not in pivs:
            pivs[j]=bw.primitive(z)
            return True
        p=pivs[j]; a,b=p[j],z[j]
        z=bw.primitive({i:v for i in z.keys()|p.keys() if (v:=a*z.get(i,0)-b*p.get(i,0))})
    return False


def ranks(coeff,order,point):
    gs=cut.generators(order,point)
    individual=[]
    joined={}
    anchors=[]
    for pos in range(4):
        piv={}
        for A in bw.bases:
            for axis,(L,eta) in enumerate(gs[10+5*pos:15+5*pos]):
                z=row(A,L,eta,coeff)
                add(z,piv)
                if add(z,joined): anchors.append((pos+1,A,axis))
        individual.append(len(piv))
    return individual,len(joined),anchors


def main():
    assert sha256((HERE/"cut_ward_rank.py").read_bytes()).hexdigest()==PIN
    coeff=kernel()
    d,n,pts=ranks(coeff,cut.order,cut.point)
    print("four individual edge increments",d,"combined increment",n,"first anchors",pts[:2],flush=True)
    p=(1,)*6
    d,n,pts=ranks(coeff,cut.order,p)
    print("barycenter increments",d,"combined",n,flush=True)


if __name__=="__main__":
    main()
