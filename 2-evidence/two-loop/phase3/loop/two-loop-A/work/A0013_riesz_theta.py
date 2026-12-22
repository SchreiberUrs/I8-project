"""Three-path Fourier transform for exact angular two-loop Taylor residues.
Compare with an independent normal-Wick derivative and projective reduction.
The tangent metric is Euclidean on the chosen axes by complexification.
"""
from collections import Counter
from functools import cache
from fractions import Fraction as Q
from itertools import product
from math import factorial as fact,comb,prod
from pathlib import Path
from time import perf_counter
import json
import physical_gravitino_cut
from flint import fmpz_mpoly_ctx
from A0004_tensor import radial,rising
from A0004_vacuum import half_gamma
from A0013_angular_transfer import controls,odd,rising2,legendre_int,log_multiplier

@cache
def differential(a,e,m):
    # Coefficients of d_x^e Delta_U^m |x|^(2a-11) at |x|=1.
    k=len(e);zero=(0,)*k
    poly={(zero,0,2*a-11):1}
    for _ in range(m):
        dest=Counter()
        for (f,h,s),v in poly.items():
            if h:dest[f,h-1,s]+=2*h*(2*h+1)*v
            dest[f,h,s-2]+=s*(4*h+3)*v
            dest[f,h+1,s-4]+=s*(s-2)*v
        poly=dest
    for i,der in enumerate(e):
        for _ in range(der):
            dest=Counter()
            for (f,h,s),v in poly.items():
                F=list(f)
                if F[i]:
                    F[i]-=1;dest[tuple(F),h,s]+=f[i]*v;F[i]+=1
                F[i]+=1;dest[tuple(F),h,s-2]+=s*v
            poly=dest
    result=Counter()
    for (f,h,s),v in poly.items():result[f,h]+=v
    return {key:v for key,v in result.items() if v}

@cache
def sphere(e,h):
    if any(i%2 for i in e):return Q(0)
    return Q(prod(odd(j-1) for j in e)*rising2(3,h),rising2(11,h+sum(e)//2))

@cache
def rieszscale(a):
    return half_gamma(5-a)/fact(a-1)

def folded_three(P):
    out=Q()
    for (e,h),x in P[0].items():
        for (f,j),y in P[1].items():
            g=tuple(a+b for a,b in zip(e,f));w=x*y
            for (t,l),z in P[2].items():
                out+=w*z*sphere(tuple(a+b for a,b in zip(g,t)),h+j+l)
    return out

def fourier(abc,es,rs):
    t=sum(sum(e) for e in es)//2+sum(rs)
    assert sum(sum(e) for e in es)%2==0 and sum(abc)==11+t
    P=[differential(a,e,m) for a,e,m in zip(abc,es,rs)]
    return Q((-1)**t,4**t*2)*prod(rieszscale(a) for a in abc)/half_gamma(5)*folded_three(P)

# Independent Schwinger Gaussian with three dependent routed vectors.
R=fmpz_mpoly_ctx.get(('A','B','C'))
A,B,C=R.gens();one=R.constant(1);zero=R.constant(0)
cov=((B+C,-C,-B),(-C,A+C,-A),(-B,-A,A+B))

@cache
def scalar(seq):
    if not seq:return one
    if len(seq)%2:return zero
    i,*rest=seq;out=zero
    for j,m in Counter(rest).items():
        src=list(rest);src.remove(j)
        out+=m*cov[i][j]*scalar(tuple(src))
    return out

def ordered(x):return tuple(sorted(tuple(sorted(a)) for a in x))

@cache
def radial_wick(pairs):
    # Polynomial value and 2*d/dnu for nu=2 contracted normal components.
    if not pairs:return one,zero
    (i,j),*tail=pairs
    x,y=radial_wick(tuple(tail));s=2*cov[i][j]*x;ds=2*cov[i][j]*(x+y)
    for (k,l),mul in Counter(tail).items():
        rem=list(tail);rem.remove((k,l))
        for b,c in ((k,l),(l,k)):
            v,w=radial_wick(ordered(rem+[(j,c)]))
            s+=mul*cov[i][b]*v;ds+=mul*cov[i][b]*w
    return s,ds

def Wick_gram(axes,pairs):
    # Split each full U dot into an axial product and an orthogonal two-normal dot.
    G={ (tuple(sorted(axes)),()):1 }
    for i,j in pairs:
        z=Counter()
        for (v,p),w in G.items():
            z[tuple(sorted(v+(i,j))),p]+=w;z[v,ordered(p+((i,j),))]+=w
        G=z
    d=zero;value=zero
    for (v,p),w in G.items():
        q=scalar(v);v0,v1=radial_wick(p)
        value+=w*q*v0;d+=w*q*v1
    return value,d

@cache
def direct_poly(ell,vector,invariants):
    # 2^ell times the solid Legendre harmonic of sum_i vector[i] q_i,U.
    coeff=legendre_int(ell);out=zero;plain=zero
    A0=[(i,c) for i,c in enumerate(vector) if c]
    pairs=[((i,j),a*b) for i,a in A0 for j,b in A0]
    for h,val in enumerate(coeff):
        for seq in product(A0,repeat=ell-2*h):
            axial=tuple(i for i,_ in seq);w=prod(x for _,x in seq)*val
            for pair_terms in product(pairs,repeat=h):
                inv=tuple(q for q,_ in pair_terms)+invariants
                v,d=Wick_gram(axial,inv);p=w*prod(s for _,s in pair_terms)
                out+=p*d;plain+=p*v
    assert not plain
    return out

@cache
def polarization(ell,vector,invariants):
    # r_i=q_{i,U}^2. On the conditioned plane the harmonic becomes
    # 2^ell P_ell(0)|sum vector_i q_i|^ell. Include the Funk-Hecke multiplier.
    S=fmpz_mpoly_ctx.get(('r0','r1','r2'));r=S.gens()
    def twice_dot(i,j):return 2*r[i] if i==j else r[3-i-j]-r[i]-r[j]
    norm=sum((a*b*twice_dot(i,j) for i,a in enumerate(vector) for j,b in enumerate(vector)),S.constant(0))
    # The diagonal and both orders give even coefficients in twice the squared norm.
    assert all(int(w)%2==0 for _,w in norm.terms())
    norm=S.from_dict({tuple(map(int,key)):int(w)//2 for key,w in norm.terms()})
    p=norm**(ell//2)
    for i,j in invariants:p*=twice_dot(i,j)
    scale=Q(legendre_int(ell)[-1],2**len(invariants))*log_multiplier(ell)
    return {tuple(map(int,key)):scale*int(v) for key,v in p.terms()}

@cache
def integrate_poly(abc,exps,ell,vec,inv):
    nbase=ell//2+len(inv)
    pw=sum(sum(e) for e in exps)
    assert pw%2==0
    rr=pw//2+nbase
    assert sum(abc)==11+rr
    P=direct_poly(ell,vec,inv)
    for powers in zip(*exps):
        P=P*scalar(tuple(i for i,v in enumerate(powers) for _ in range(v)))
    return sum((Q(int(v)*prod(rising(a,int(j)) for a,j in zip(abc,key)),2**rr)*
        radial(11+2*rr,*(a+int(j) for a,j in zip(abc,key))) for key,v in P.terms()),Q())

def checks():
    start=perf_counter();rows=[]
    cases=[(2,(1,0,0),()),(2,(1,2,-1),((0,1),(2,2))),
        (4,(1,-1,0),((1,2),)),(6,(0,1,0),((0,0),(0,1)))]
    for ell,vec,inv in cases:
        terms=polarization(ell,vec,inv)
        for es in [((0,0),(0,0),(0,0)),((1,0),(1,0),(0,0)),((1,1),(0,1),(1,0))]:
            r=sum(sum(e) for e in es)//2+ell//2+len(inv)
            for x in ((2,4),(5,2),(3,5)):
                abc=x+(11+r-sum(x),)
                direct=integrate_poly(abc,es,ell,vec,inv)
                value=sum((v*fourier(abc,es,rs) for rs,v in terms.items()),Q())
                assert value==direct,(abc,es,vec,value,direct)
                rows.append(dict(ell=ell,vec=vec,inv=inv,abc=abc,exponents=es,pole=str(direct),radial_monomials=len(terms)))
    assert sum(r['pole']!='0' for r in rows)>=25
    return dict(cases=rows,seconds=perf_counter()-start)
if __name__=='__main__':controls();print(json.dumps(checks(),indent=2))
