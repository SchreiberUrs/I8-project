"""Component rigid Ward transport of a bottom-flux cut into a one-gravitino cut."""
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import permutations
from pathlib import Path
import bosonic_null_check as bc
import bosonic_null_flux as b
import rs_null_flux as r

HERE=Path(__file__).resolve().parent
INPUTS={"bosonic_null_check.py":"1c1279f532a015f198286b66b10f912c6fe4e3f99d17d15bebf2bc19ded22776",
        "rs_null_flux.py":"24324beac105d9ca7e092eed4959640cdfe3d04d0ffef23f3f34ebc21be17c34"}


def add(*terms):
    z=defaultdict(int)
    for a,x in terms:
        for i,c in x.items():
            z[i]+=a*c
    return r.clean(z)


def waves(order,point,t):
    axes=[r.cut.basis[k] for k in order]
    nodes=[r.cut.scale(Q(1,sum(point)),v) for v in r.cut.routed(order,point)]
    dual=r.cut.smoothing(axes,nodes)
    ps=[(*a,*(t*t*q for q in w),Q(t)) for a,w in zip(nodes,dual)]
    fs=[]
    for j,i in enumerate(order):
        f=defaultdict(int)
        for a,(x,y) in enumerate(zip(ps[j+1],ps[j])):
            m,c=b.wedge((a,)+bc.forms[i][1:])
            f[m]+=(x-y)*c
        fs.append(r.clean(f))
    return ps,fs


def derivative(p,C,sign):
    z=defaultdict(int)
    for mask,c in C.items():
        for i,a in enumerate(p):
            if a:
                n,d=b.wedge((i,)+b.items(mask))
                z[n]+=sign*a*c*d
    return r.clean(z)


def superflux(F,xi):
    z=defaultdict(int)
    for f,c in F.items():
        seq=b.items(f)
        line=r.blade(seq,xi)
        for w in range(11):
            v=r.dual(w)
            for m,d in line:
                for n,a in r.blade((v,),m): z[32*w+n]+=c*d*a/12
            for k,d in b.interior(v,seq):
                for n,a in r.blade(b.items(k),xi): z[32*w+n]-=c*d*a/4
    return r.clean(z)


def superh(p,H,xi):
    z=defaultdict(int)
    for h,c in H.items():
        u,v=b.sym_indices(h)
        for w,i in (((u,v),(v,u)) if u!=v else ((u,v),)):
            for k,d in enumerate(p):
                if d:
                    for n,a in r.blade((i,k),xi): z[32*w+n]-=c*d*a/4
    return r.clean(z)


def Qbos(p,z,xi):
    C={k:c for k,c in z.items() if k>0}
    H={k:c for k,c in z.items() if k<0}
    return add((1,superflux(derivative(p,C,-1),xi)),(1,superh(p,H,xi)))


def bos(z,F,pl,pr):
    out=defaultdict(int)
    for f,d in F.items():
        for j,v in z.items():
            for i,a in enumerate(pl if j<0 else pr):
                if a:
                    for k,c in b.step(f,i,j):
                        cs_sign=-1 if j>0 and k>0 else 1
                        out[k]+=cs_sign*v*a*c*d/6
    return r.clean(out)


def spin(z,F,pl):
    current=add(*((d,r.operate(z,lambda j:r.vertex(b.items(f),j))) for f,d in F.items()))
    return add(*((-a/324,r.operate(current,lambda j:r.prop(i,j))) for i,a in enumerate(pl) if a))


def quotient(z,p):
    gauge=[(c,{32*v+m:-a/p[0] for v,a in enumerate(p) if a}) for m,c in z.items() if m<32]
    return add((1,z),*gauge)


def evaluate(t,I,xi=10,order=tuple(range(5))):
    ps,fs=waves(order,bc.point,t)
    C=bc.tester(I,ps[5])
    q=superflux(fs[4],xi)
    assert all(not superflux(f,xi) for f in fs[:4])
    mix=spin(q,derivative(ps[5],C,-1),ps[4])
    R=Qbos(ps[5],C,xi)
    Z=C
    for j in range(4,-1,-1):
        R=spin(R,fs[j],ps[j])
        Z=bos(Z,fs[j],ps[j],ps[j+1])
        if j<4: mix=spin(mix,fs[j],ps[j])
    W=Qbos(ps[0],Z,xi)
    return [quotient(T,ps[0]) for T in (W,R,mix)]


def main():
    for name,h in INPUTS.items():
        assert sha256((HERE/name).read_bytes()).hexdigest()==h
    assert r.blade(tuple(range(11)),0)==((0,-1),)
    checked=0
    for t in (-1,1):
        for prefix in permutations(range(4)):
            for I in bc.labels:
                W,R,M=evaluate(Q(t),I,order=prefix+(4,))
                assert not add((1,W),(-1,R),(-1,M)),(t,prefix,I)
                checked+=1
    W,R,M=evaluate(Q(1),(0,1,2),order=(0,2,3,1,4))
    print("exact complete output Ward identities",checked,"three terms on component 288",
          W.get(288),R.get(288),M.get(288))


if __name__=="__main__":
    main()
