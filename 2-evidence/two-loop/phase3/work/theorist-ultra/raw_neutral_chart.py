"""A parameter-independent neutral transfer on the entire covariant CJS field space."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
import hard_raw_line as raw
pf,s,r,B,hc=raw.pf,raw.s,raw.r,raw.B,raw.hc
bp=pf.bp;base=tuple(Q(i==4) for i in range(11))


def boost(z,k,odd,inverse):
    def bw(i): return int(i==4)-int(i==9)
    sign=-1 if inverse else 1
    if odd: return {j:c*Q(k)**(sign*(bw(j//32)+int(bool((j%32)&16)))) for j,c in z.items()}
    return {j:c*Q(k)**(sign*sum(map(bw,B.items(j) if j>0 else B.sym_indices(j)))) for j,c in z.items()}


def frame(z,p,odd,inverse=False):
    if inverse: return boost(pf.move(z,p,-1,odd),p[4],odd,True)
    return pf.move(boost(z,p[4],odd,False),p,1,odd)


def contract(z,F,L,R,odd): return s.spin(z,F,L) if odd else s.bos(z,F,L,R)


@lru_cache(maxsize=None)
def column(h,F,odd,j):
    L=tuple(base[i]-(h[i] if i<5 else 0) for i in range(11))
    Z=contract({j:Q(1)},dict(F),L,base,odd)
    return tuple(pf.move(Z,L,-1,odd).items())


def step(z,h,F,odd):
    return s.add(*((c,dict(column(h,F,odd,j))) for j,c in z.items()))


def verify_in_frames(h,fs,slots):
    for label in (0,6,7):
        H=h[label]; F=tuple(s.derivative(H+(0,)*6,slots[label][1],1).items()); k=Q(-3)
        # Choose velocity with both normal and dual components, transverse to the neutral transfer.
        w=[Q(2),Q(3),Q(1),Q(-2),0,Q(1),Q(-1),Q(2),Q(-3),0,Q(4)]
        j=next(j for j in range(4) if H[j])
        w[5+j]-=sum(a*b for a,b in zip(H,w[5:9]))/H[j]
        R=raw.ff.lc.shell(k,w)
        L=tuple(x-y for x,y in zip(R,H+(0,)*6))
        for odd in (False,True):
            fields=range(352) if odd else bp.allC+bp.allH
            z={a:Q((a*7+13)%19-9) for a in fields}
            orig=frame(z,R,odd)
            assert frame(orig,R,odd,True)==r.clean(z)
            direct=contract(orig,dict(F),L,R,odd)
            got=frame(s.add((k,step(z,H,F,odd))),L,odd)
            assert direct==got,(label,odd)
        print("full raw neutral matrix dense-vector identity",label,flush=True)


def rank_with_components(cols):
    piv={}; nz=0
    for z in cols:
        nz+=bool(z); z=dict(z)
        while z:
            i=min(z); c=z[i]
            if i not in piv:
                piv[i]={j:a/c for j,a in z.items()}
                break
            z=s.add((1,z),(-c,piv[i]))
    return len(piv),nz


def ranks(h,slots,labels):
    F=[tuple(s.derivative(h[i]+(0,)*6,slots[i][1],1).items()) for i in labels]
    ans=[]
    for odd in (False,True):
        fields=range(352) if odd else bp.allC+bp.allH
        Z=[bp.filt.prop(base,{j:Q(1)}) if odd else {j:Q(1)} for j in fields]
        vals=[]
        for i,f in zip(labels,F):
            Z=[step(z,h[i],f,odd) for z in Z]
            vals.append(rank_with_components(Z))
        ans.append(vals)
    return ans


if __name__=="__main__":
    import sys
    assert sha256((pf.HERE/"hard_raw_line.py").read_bytes()).hexdigest()=="bc0e8309d7a3fca6c4d2c98c32051ae5de053f49ceb876080060fc5bade4d320"
    h,slots,_=hc.row(0,0,0); _,fs=raw.prepare(0,0,0)
    verify_in_frames(h,fs,slots)
    for labs in ((0,2,4,5),(1,6,3,7),(2,3,6,7),(0,1,2,3)):
        print("raw cumulative ranks and supported columns",labs,ranks(h,slots,labs),flush=True)
