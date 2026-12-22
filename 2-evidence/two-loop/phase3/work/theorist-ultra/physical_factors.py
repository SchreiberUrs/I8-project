"""Rank factorizations of two oriented first-normal physical currents at one cut point."""
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import mixed_physical_cut as m

s,r,b,bc=m.s,m.r,m.b,m.bc
order=tuple(range(5))
HERE=Path(__file__).resolve().parent
PIN="f848d0b880b78a3d508769b1e85506ef9012fec99c59285f203b0cfd8a6a1e94"


def vw(i):
    return int(i<5)-int(5<=i<10)


def twice_rs_weight(j):
    v,k=divmod(j,32)
    return 2*(vw(v)+k.bit_count())-5


def factor(columns):
    # Find a column-space basis and the dual coefficient tests on right sources.
    vecs=[]; duals=[]; piv=[]
    for src,z in columns.items():
        z=z.copy()
        for k,L in enumerate(vecs):
            c=z.get(piv[k],0)
            if c:
                duals[k][src]=c
                z=s.add((1,z),(-c,L))
        if z:
            i=min(z)
            c=z[i]
            piv.append(i); vecs.append({j:v/c for j,v in z.items()}); duals.append({src:c})
    for src,z in columns.items():
        assert s.add(*((row.get(src,0),v) for v,row in zip(vecs,duals)))==z
    return list(zip(vecs,duals))


def get_factors():
    ps,fs=s.waves(order,bc.point,Q(1))
    right=ps[5]
    ferm={}
    for j in range(352):
        wt=twice_rs_weight(j)
        if wt<3: continue
        v,k=divmod(j,32)
        source=s.add((1,{j:Q(1)}),(-right[r.dual(v)]/right[0],{160+k:Q(1)}))
        z=s.add(*((a/81,r.operate(source,lambda j:r.prop(i,j))) for i,a in enumerate(right) if a))
        for l in range(4,-1,-1):
            z=s.spin(z,fs[l],ps[l])
        z=s.quotient(z,ps[0])
        ferm[j]={i:c for i,c in z.items() if wt-twice_rs_weight(i)==10}
    mix={}
    for I in combinations(range(11),3):
        wt=sum(map(vw,I))
        if wt<2: continue
        C=bc.tester(I,right)
        z=s.spin(m.odd,s.derivative(right,C,-1),ps[4])
        for l in range(3,-1,-1):
            z=s.spin(z,fs[l],ps[l])
        z=s.quotient(z,ps[0])
        mix[b.wedge(I)[0]]={i:c for i,c in z.items() if 2*wt-twice_rs_weight(i)==11}
    F=factor(ferm); M=factor(mix)
    # A right form functional is converted to its metric-dual three-vector.
    formpairs=[]
    for v,row in M:
        z={}
        for I,c in row.items():
            d,sgn=b.lowered(I)
            z[d]=sgn*c
        formpairs.append((v,z))
    return F,formpairs


def main():
    assert sha256((HERE/'mixed_physical_cut.py').read_bytes()).hexdigest()==PIN
    F,M=get_factors()
    print("ranks",len(F),len(M),"factor sizes",
          [(len(z),len(a)) for z,a in F],[(len(w),len(c)) for w,c in M])
    assert sum(z.get(289,0)*f.get(47,0) for z,f in F)==Q(36044800,453789*1024)
    assert sum(z.get(289,0)*c.get(b.wedge((5,6,7))[0],0) for z,c in M)==Q(8800,453789)


if __name__=='__main__':
    main()
