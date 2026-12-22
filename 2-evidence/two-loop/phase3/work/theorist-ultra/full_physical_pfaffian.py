"""Unrestricted 56-mode physical cut in the nonzero canonical seed chart."""
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from hashlib import sha256
import seven_leg_pfaffian as v
import unrestricted_supercut as u
b,p,ct,r=v.b,v.pf,v.ct,v.r
HERE=Path(__file__).resolve().parent
PINS={"seven_leg_pfaffian.py":"e01e085269f4acf4fa9283e5368a60755cf7a53ff804cbb85e06846cb8f93aaf",
      "unrestricted_supercut.py":"69dbbeda0982cc9eede598add3896f5cca9c61965b060fcaa9bcda4542a0f8b2"}


def frame_charge(p,den,q,axis,outer):
    # Inverse Lorentz transport to a tangent momentum, then parameter modulo its slash kernel.
    z={m:Q(c,den) for m,c in enumerate(q) if c}
    slope=Q(p[axis],den)
    fq=ct.gamma({1<<(5+axis):1/slope},z)
    shift={1<<i:Q(p[i],den) for i in range(5,11) if p[i]}
    z=v.s.add((1,z),(-Q(1,2),ct.gamma(shift,fq)))
    return {m^(1<<axis):sgn*c/slope for m,c in z.items() if m&(1<<axis)
            for sgn in [(-1)**((m% (1<<axis)).bit_count())]}


def frames(order,point):
    mom=b.geometry(order,point,1); d=mom[0][-1]
    momenta=[mom[0]]+[tuple(y-x for x,y in zip(mom[j],mom[j+1])) for j in range(5)]+[mom[-1]]
    frame=[]
    for leg,k in enumerate(momenta):
        outer=leg in (0,6)
        idx=0 if outer else order[leg-1]
        axes=tuple(j for j in range(5) if j!=idx)
        screen=sum(1<<j for j in axes)
        slot=pairs=list(combinations(axes,2))
        a=(1 if leg==0 else 4) if outer else p.seed[idx]
        two=[uv for uv in pairs if (a in uv)==outer]
        creates=[sum(1<<j for j in uv) for uv in two]
        creates += sorted(m for m in range(32) if not m&(1<<idx) and
                          (m.bit_count()<2 if outer else m.bit_count()>2))
        destroys=[screen^m for m in creates]
        uv=two[0]; du=tuple(j for j in axes if j not in uv)
        if outer:
            pa=Q(k[idx],d); sg=1 if leg==0 else -1
            out,c=v.upper(uv,False,a,pa,sg); back,e=v.upper(du,True,out,pa,sg)
        else:
            out,c=p.action(idx,uv,False,a); back,e=p.action(idx,du,True,out)
        assert back==a
        tangent={1<<j:Q(x,d) for j,x in enumerate(k[:5]) if x}
        def pair(m,n): return ct.beta({m:1},ct.gamma(tangent,{n:1}))
        norm_factor=c*e/pair(creates[0],destroys[0])
        norms=[norm_factor*pair(m,n) for m,n in zip(creates,destroys)]
        assert all(norms)
        frame.append((k,idx,outer,creates,destroys,norms))
    return frame,d


def full(order,point):
    _,R=u.analyze(order,point,1)
    F,den=frames(order,point)
    mat=[]
    for z in R:
        left=[]; right=[]
        for j,(mom,i,outer,cs,ds,norms) in enumerate(F):
            q=frame_charge(mom,den,z[32*j:32*(j+1)],i,outer)
            left.extend(q.get(m,0) for m in cs)
            right.extend(q.get(m,0)*n for m,n in zip(ds,norms))
        mat.append(left+right)
    n=len(mat)
    assert n==56
    for j in range(n):
        k=next(i for i in range(j,n) if mat[i][j])
        mat[j],mat[k]=mat[k],mat[j]
        pivot=mat[j][j]; mat[j]=[Q(x,pivot) for x in mat[j]]
        for i in range(n):
            c=mat[i][j]
            if c and i!=j: mat[i]=[x-c*y for x,y in zip(mat[i],mat[j])]
    P=[[-x for x in z[n:]] for z in mat]
    assert all(P[i][j]==-P[j][i] for i in range(n) for j in range(n))
    return P,F


if __name__=="__main__":
    for n,h in PINS.items(): assert sha256((HERE/n).read_bytes()).hexdigest()==h
    for point in (p.point,(1,1,1,1,1,1),(3,1,4,1,5,9)):
        A,_=full(p.order,point); _,S,_=v.make(p.order,point,p.seed,p.left,p.right,with_matrix=True)
        lite=[8*i+j for i in range(7) for j in range(3)]
        assert S==[[A[i][j] for j in lite] for i in lite]
        print(point,"nonzero unrestricted two-creation coordinates",
              sum(bool(A[i][j]) for i,j in combinations(range(56),2)),flush=True)

