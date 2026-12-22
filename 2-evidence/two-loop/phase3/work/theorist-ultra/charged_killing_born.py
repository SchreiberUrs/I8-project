"""First bosonic charged response: test its linearized Killing equation in the regular Fourier chart."""
from itertools import combinations
from functools import lru_cache
from fractions import Fraction as Q
from collections import defaultdict,Counter
import json
import hard_centre as hc
from hard_centre import G
from charged_recoil_ward import physical
s,r,ct=hc.s,hc.r,hc.ct
def clean(z):return {k:v for k,v in z.items() if v}
def vec(p):return {i:Q(x) for i,x in enumerate(p) if x}
def wedge(p,C):return G["formwed_vec"](vec(p),C)
def upper_pull(C,rho):
    d={}
    for m,c in C.items():
        w={0:Q(c)}
        for i in range(11):
            if not m>>i&1:continue
            z={1<<i:Q(1)}
            if i<4 and rho[i]:z[1<<9]=-Q(rho[i])
            if i==4:z.update({1<<(5+k):Q(x) for k,x in enumerate(rho) if x})
            w=ct.exterior(w,z)
        d=s.add((1,d),(1,w))
    return d
def dot(p,q):return sum(p[i]*q[r.dual(i)] for i in range(11))
def rotmom(h,rho):
    return tuple(h)+tuple(h[4]*x for x in rho)+(-sum(x*y for x,y in zip(h,rho)),0)
@lru_cache(None)
def dm(mask):
    a=[r.dual(i) for i in range(11) if mask>>i&1]
    return sum(1<<i for i in a),(-1)**sum(i>j for k,i in enumerate(a) for j in a[k+1:])
def lower(x):return {m:c*t for k,c in x.items() for m,t in [dm(k)]}
def pair(x,y):return sum(c*y.get(m,0) for m,c in x.items())
def stress(x,y):
    a=[G['formcontract'](x,i) for i in range(11)];b=[G['formcontract'](y,i) for i in range(11)]
    # formcontract removes the indicated raised basis blade. The output slot here is the coefficient of a raised basis vector.
    bl=list(map(lower,b));scalar=pair(x,lower(y))
    return clean({(i,j):pair(a[i],bl[j])+pair(a[j],bl[i])-(i==r.dual(j))*scalar for i in range(11) for j in range(11)})
def cs(x,y):
    z=lower(ct.exterior(x,y));out={}
    for m,c in z.items():
        k=2047^m;seq=[i for i in range(11) if k>>i&1]+[i for i in range(11) if m>>i&1]
        out[k]=c*(-1)**sum(a>b for j,a in enumerate(seq) for b in seq[j+1:])
    return out
def flattr(q,D):
    pp=dot(q,q);assert pp
    sig=clean({m:sum(q[r.dual(i)]*D.get((i,m),0) for i in range(11))/pp for m in range(32)})
    return s.add((1,D),(-1,{(i,m):xi*c for i,xi in enumerate(q) for m,c in sig.items()})),sig
def fields(d,idx):
    g,j=d["support"][idx];V=d['frames'][str(j)];mp=d['center_maps'][idx];ell=list(map(Q,mp['ell']));de=mp['delta']
    def trans(v):return tuple(Q(x)+sum(a*b for a,b in zip(ell,v))*dd for x,dd in zip(v,de))+(0,)
    for k in V[:3]:
        for p in V[3:]:
            h=trans(tuple(a+b for a,b in zip(k,p)));a=trans(p)
            yield h,hc.form(h,a)
def test(h,C,ori,axis,rho):
    b=8+ori;k=rotmom(hc.geom()[b],rho);cb=upper_pull(hc.exceptional(ori,axis)[b][1],rho);fb=wedge(k,cb)
    p=h+(0,)*6;f=wedge(p,C);q=tuple(a+b for a,b in zip(k,p));pp=dot(q,q)
    if not pp or not C:return None
    th=stress(f,fb);trace=sum(th.get((i,r.dual(i)),0) for i in range(11))/Q(9)
    H=clean({(i,j):-(th.get((i,j),0)-int(i==r.dual(j))*trace)/pp for i in range(11) for j in range(11)})
    c={m:u/pp for m,u in cs(f,fb).items()} # signed Hodge operator fixed by the stated Clifford frame
    fixed={0:Q(1)};lam=s.add((Q(1,4),G["slash"](C,fixed)))
    gh=G["q_even"](vec(q),fixed,H,{});gc=G["q_even"](vec(q),fixed,{},c);gl=G["q_even"](vec(k),lam,{},cb)
    out=s.add((1,gh),(1,gc),(1,gl));rem,sig=flattr(q,out)
    return gh,gc,gl,rem,sig,pp
def main():
    d=json.loads((hc.HERE/'clebsch-regular-detector.json').read_text());rho=d['charged_recoil']['covector'];cc=Counter()
    for row in (0,34,124,213):
        for h,C in fields(d,row):
            for ori,axis in [(0,0),(0,1),(1,0),(1,2)]:
                res=test(h,C,ori,axis,rho)
                if not res:continue
                gh,gc,gl,rem,sig,pp=res;cc[bool(gh),bool(gc),bool(gl),bool(rem),bool(sig)]+=1
                if rem:
                    print("first nonzero residual",row,ori,axis,pp,len(rem),next(iter(rem.items())),flush=True)
                    raise ArithmeticError("non-gradient first charged Killing variation")
    print("one-neutral regular SUSY return in de Donder and Lorenz gauges",cc,flush=True)
if __name__=='__main__':main()
