"""Separable exact simplex transforms, trace-rich Cartesian Fourier kernels and independent two-loop periods."""
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import product
from math import comb,factorial as fact,prod
from pathlib import Path
from time import perf_counter
import json
from B10_angular_residue import half,W
D=11

@cache
def simplex(d,k):
    if not d:return ((),)
    return tuple((j,)+s for j in range(k+1) for s in simplex(d-1,k-j))
@cache
def st2(n,k):
    if k<0 or k>n:return 0
    if not n:return 1
    return k*st2(n-1,k)+st2(n-1,k-1)
@cache
def st1(n,k):
    if k<0 or k>n:return 0
    if not n:return 1
    return st1(n-1,k-1)-(n-1)*st1(n-1,k)
def maps(k):
    return [[[fun(a,b) for b in range(k+1)] for a in range(k+1)] for fun in (
       lambda a,b:fact(a)*st2(b,a),lambda a,b:comb(a,b) if b<=a else 0,
       lambda a,b:(-1)**(a-b)*comb(a,b) if b<=a else 0,lambda a,b:Q(st1(b,a),fact(b)))]
def transform(P,d,k,sides,adjoint=False):
    ops=[(v,z) for v in sides for z in range(d)]
    if adjoint:ops.reverse()
    for G,ax in ops:
        new={}
        for src,c in P.items():
            s=src[ax];top=k-sum(src)+s
            for z in range(top+1):
                term=G[s][z] if adjoint else G[z][s]
                if term:
                    dst=src[:ax]+(z,)+src[ax+1:]
                    new[dst]=new.get(dst,0)+term*c
        P={u:x for u,x in new.items() if x}
    return P
def sample(P,t):return sum(c*prod(x**n for n,x in zip(a,t)) for a,c in P.items())
def moment(k):
    if any(x%2 for x in k):return Q()
    return Q(prod(prod(range(x-1,0,-2)) for x in k),prod(D+2*i for i in range(sum(k)//2)))
def scheme(d,k):
    f,g,ig,iv=maps(k)
    ids=simplex(d,k)
    mu={a:moment(a) for a in ids if all(x%2==0 for x in a)}
    weights=transform(mu,d,k,(ig,iv),True)
    return ids,(f,g),(ig,iv),weights
def simplex_test():
    sets=[]
    for d,k in [(3,7),(5,5),(11,3)]:
        ids,forward,back,weights=scheme(d,k)
        P={a:Q((i*i+17*i+41)%29-14,(i%5)+1) for i,a in enumerate(ids)}
        P={a:v for a,v in P.items() if v}
        vals=transform(P,d,k,forward)
        recovered=transform(vals,d,k,back);assert recovered==P
        for i,a in enumerate(ids):
            if i%11==0:assert vals.get(a,0)==sample(P,a)
        direct=sum(v*moment(a) for a,v in P.items())
        assert direct==sum(w*vals.get(a,0) for a,w in weights.items())
        sets.append([d,k,len(ids),len(weights),str(direct)])
    return sets

def lap(P):
    ans={}
    for a,v in P.items():
        for i,s in enumerate(a):
            if s>=2:
                k=a[:i]+(s-2,)+a[i+1:]
                ans[k]=ans.get(k,0)+v*s*(s-1)
    return {a:v for a,v in ans.items() if v}
def radial_Fourier(P,den):
    # Remove the scalar Riesz factor and (-i)^n. On the kinetic sphere this
    # is the full punctured Fourier transform of P(k)/(k^2)^den.
    n=sum(next(iter(P)));s=Q(den)-Q(D,2);ans={};term=P
    for j in range(n//2+1):
        val=Q(2)**(n-2*j)*prod(s-b for b in range(n-j))/fact(j)
        for key,c in term.items():ans[key]=ans.get(key,0)+val*c
        term=lap(term)
    return {a:v for a,v in ans.items() if v}
def multiply(P,R):
    out={}
    for a,c in P.items():
        for b,t in R.items():
            k=tuple(i+j for i,j in zip(a,b));out[k]=out.get(k,0)+c*t
    return {k:v for k,v in out.items() if v}
def heat(pol,powers,p):
    deg=[sum(next(iter(a))) for a in pol];n=sum(deg);t=2*D+n-2*sum(powers);d=len(p)
    if t<0:return Q(),0
    S=n+t
    ids,fwd,inv,weights=scheme(d,S)
    blocks=[transform(radial_Fourier(P,a),d,S,fwd) for P,a in zip(pol,powers)]
    integrand=sum(w*prod(B.get(k,0) for B in blocks)*sum(a*b for a,b in zip(p,k))**t for k,w in weights.items())
    k0=(D-1)//2
    scale=Q(2)**(-D-1)*(-1)**((n+t)//2)/(half(k0)*fact(t))
    scale*=prod(Q(2)**(D-2*a)*half(k0-a)/fact(a-1) for a in powers)
    return scale*integrand,len(ids)

def projective(pol,powers,p):
    # Independent fixed-parameter Wick contractions, including diagonal path
    # self-pairs, nonzero contractions on the same index and the Taylor exponential.
    n=sum(sum(next(iter(g))) for g in pol);t=2*D+n-2*sum(powers);norm=sum(x*x for x in p)
    if t<0:return Q()
    result=Q()
    for selected in product(*(g.items() for g in pol)):
        coeff=prod(v for _,v in selected);legs=tuple((i,j) for i,(a,_) in enumerate(selected) for j,z in enumerate(a) for _ in range(z))
        @cache
        def walk(L,single,edges,delta):
            if not L:
                h=t-single
                if h<0 or h%2:return Q()
                z=h//2;level=single+edges+z;dim=D+2*level
                B=[a+b+z for a,b in zip(powers,delta)];assert sum(B)==dim
                z0=prod(half((dim-1)//2-l)/fact(a-1) for l,a in zip(B,powers))/(2*half((dim-1)//2))
                return z0*Q((-norm)**z,fact(z))
            i,j=L[0];out=Q()
            plus=lambda b,c:tuple(t+int(k==b)+int(k==c) for k,t in enumerate(delta))
            if p[j]:
                e=[k for k in range(3) if k!=i]
                out+=p[j]*walk(L[1:],single+1,edges,plus(*e))
            for z,(k,ix) in enumerate(L[1:],1):
                if ix!=j:continue
                R=L[1:z]+L[z+1:]
                for a in range(3):
                    if a not in (k,i):out+=Q(1 if k==i else -1,2)*walk(R,single,edges+1,plus(a,3))
            return out
        result+=coeff*walk(legs,0,0,(0,0,0))
    return result

def main():
    tick=perf_counter();grid=simplex_test();rows=[]
    X={(1,0,0):2,(0,1,0):-1};Y={(0,1,0):3,(0,0,1):1};Z={(1,0,0):1,(0,0,1):-2};one={(0,0,0):1}
    xx=multiply(X,X);xy=multiply(X,Y);zz=multiply(Z,Z)
    trace={(2,0,0):1,(0,2,0):1,(0,0,2):1}
    for pol,cond in [((trace,xy,zz),[(4,4,4),(3,5,4),(4,3,6)]),((xx,Y,Z),[(3,4,4),(3,5,4)]),
        ((multiply(trace,X),Y,one),[(3,4,4),(4,4,5)]),((xy,zz,one),[(3,3,6),(4,5,3)])]:
        for ex in cond:
            for p in ((1,2,-1),(3,-1,2)):
                u,n=heat(pol,ex,p);w=projective(pol,ex,p);assert u==w,(ex,p,u,w)
                rows.append([list(ex),list(p),n,str(u)])
    dst=W/'B10-simplex-sphere.json';src=(Path(__file__),W/'B10-angular-residue.json',W/'B10_angular_residue.py')
    dst.write_text(json.dumps(dict(simplex_roundtrips=grid,trace_rich_strict_period_comparisons=rows,
       nonzero_periods=sum(Q(row[-1])!=0 for row in rows),inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in src}),indent=2)+'\n',encoding='utf-8')
    print('simplexes',[a[:3] for a in grid],'periods',len(rows),'example',rows[0],round(perf_counter()-tick,2),sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()
