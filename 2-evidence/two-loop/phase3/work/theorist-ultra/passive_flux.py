"""Physical cubic of a neutral hard-centre flux as a product of two kinematical charges."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations,combinations_with_replacement
from pathlib import Path
from hashlib import sha256
import two_flux_projection as bp
import hard_centre as hc
ct,s,r,B=hc.ct,hc.s,hc.r,hc.B
HERE=Path(__file__).resolve().parent
PINS={"two_flux_projection.py":"5c4109a8c866761ed73d2de2c7e6f0edf40294c0fb2026aa521f44789cf9905a",
      "hard_centre.py":"98c6d1be589eb547c7dace2f83f583efb5cbac1e6ab823e83aa8fe080170764b"}
E=(0,1,2,3,5,6,7,8,10)


def upper(v): return {1<<i:a for i,a in enumerate(v) if a}
def spinor(v): return {1<<i:a for i,a in enumerate(v) if a}


def mobility(p,sign):
    k=Q(p[4]); w=tuple(sign*x if i in E else 0 for i,x in enumerate(p))
    square=sum(w[i]*w[r.dual(i)] for i in E)
    images=[]
    for j in range(11):
        z=defaultdict(Q,{j:1})
        if j==4:
            for i,a in enumerate(w):
                if a: z[i]+=a/k
            z[9]-=square/(2*k*k)
        z[9]-=w[r.dual(j)]/k
        images.append(r.clean(z))
    return images,w,k


def move(z,p,sign,odd):
    axes,w,k=mobility(p,sign)
    if odd:
        out=defaultdict(Q)
        for j,c in z.items():
            i,m=divmod(j,32)
            ss=s.add((1,{m:1}),(Q(1,2*k),ct.gamma(upper(w),ct.gamma({1<<9:1},{m:1}))))
            for u,a in axes[i].items():
                for n,b in ss.items(): out[32*u+n]+=c*a*b
        return r.clean(out)
    out=defaultdict(Q)
    for i,j,c in bp.metric_rows(z):
        for u,a in axes[i].items():
            for v,b in axes[j].items():
                if u<=v: out[B.sym(u,v)]+=c*a*b
    for field,c in z.items():
        if field<0: continue
        X={0:c}
        for i in B.items(field): X=ct.exterior(X,{1<<j:a for j,a in axes[i].items()})
        for m,a in X.items(): out[m]+=a
    return r.clean(out)


def screen(z,odd):
    if odd: return {j:c for j,c in z.items() if j//32 in E}
    return {j:c for j,c in z.items() if all(k in E for k in (B.items(j) if j>0 else B.sym_indices(j)))}


@lru_cache(maxsize=None)
def odd_column(state,m):
    u,k=divmod(state,32); H=defaultdict(Q); C=defaultdict(Q)
    for i in E:
        val=ct.beta({m:1},dict(r.blade((r.dual(i),),k)))
        if val: H[B.sym(i,u)]+=Q(val*(1+int(i==u)),4)
    for i,j in combinations(E,2):
        msk,sg=B.wedge((i,j,u))
        val=ct.beta({m:1},dict(r.blade((r.dual(i),r.dual(j)),k)))
        if sg and val: C[msk]-=Q(sg*val,4)
    H.update(C)
    return dict(H)


def charge(z,odd,eps,k):
    if odd:
        return s.add(*((a*c,odd_column(j,m)) for j,a in z.items() for m,c in eps.items()))
    mom=tuple(Q(k) if i==4 else Q(0) for i in range(11))
    # Restricting the vector to E removes the longitudinal gauge term at the base momentum.
    return screen(s.add(*((c,s.Qbos(mom,z,m)) for m,c in eps.items())),True)


def expected(z,odd,h,a,k):
    u=spinor(h); vv=ct.exterior(u,spinor(a))
    return charge(charge(z,odd,vv,k),not odd,u,k)


def direct(z,odd,h,a,pR):
    pR=tuple(map(Q,pR)); k=pR[4]; pL=tuple(x-y for x,y in zip(pR,tuple(h)+(0,)*6))
    C=hc.form(h,a); F=s.derivative(tuple(h)+(0,)*6,C,1)
    Y=move(z,pR,1,odd)
    Y=s.spin(Y,F,pL) if odd else s.bos(Y,F,pL,pR)
    return screen(move(Y,pL,-1,odd),odd)


def basis():
    for I in combinations(E,3): yield False,{B.wedge(I)[0]:Q(1)}
    for i,j in combinations_with_replacement(E,2):
        z=defaultdict(Q,{B.sym(i,j):1})
        trace=bp.tr(z)
        if trace:
            for a in E:
                b=r.dual(a)
                if a<=b: z[B.sym(a,b)]-=Q(trace,9)
        yield False,r.clean(z)
    for i in E:
        for m in range(16,32):
            J={32*i+m:Q(1)}
            tr=dict(r.blade((i,),m))
            for a in E:
                for n,b in ct.gamma({1<<r.dual(a):1},tr).items():
                    J[32*a+n]=J.get(32*a+n,0)-Q(b,9)
            yield True,r.clean(J)


if __name__=="__main__":
    for n,h in PINS.items(): assert sha256((HERE/n).read_bytes()).hexdigest()==h
    h=(1,0,0,0,0); a=(0,1,0,0,0)
    for R in ((0,0,0,0,1,0,0,0,0,0,0),(1,1,2,0,2,0,1,0,0,-Q(3,4),1)):
        ratios={}; nonzero=defaultdict(int)
        for odd,z in basis():
            x=expected(z,odd,h,a,R[4]); y=direct(z,odd,h,a,R)
            if x:
                j=next(iter(x)); v=y.get(j,0)/x[j]
                ratios.setdefault(odd,v)
                if y!={i:v*b for i,b in x.items()} or ratios[odd]!=v:
                    print("mismatch",odd,z,"observed ratio",v,"previous ratios",ratios,flush=True)
                    raise AssertionError
                nonzero[odd]+=1
            else: assert not y,(odd,z,y)
        print(R,"factors and nonzero test columns",ratios,dict(nonzero),flush=True)
