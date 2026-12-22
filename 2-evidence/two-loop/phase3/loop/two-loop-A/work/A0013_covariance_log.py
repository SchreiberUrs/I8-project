"""Exact two-row Gaussian log determinant on common-polarization families.
Variables b_i,o_i couple to squared path radii in the selected three-plane
and its seven-dimensional complement orthogonal to a fixed tangent momentum.
Return the difference with one of the three axes tangent or normal to H9.
"""
from fractions import Fraction as Q
from functools import cache
from math import factorial as fact,comb,prod
from collections import Counter
from itertools import product
from time import perf_counter
import json
import physical_gravitino_cut
from flint import fmpq_mpoly_ctx,fmpq,fmpz_mpoly_ctx
from A0013_angular_transfer import controls,odd,rising2
from A0013_riesz_theta import R,A,B,C,cov,scalar,radial_wick,ordered
from A0004_tensor import radial,rising

S=fmpq_mpoly_ctx.get(('b0','b1','b2','o0','o1','o2'))
src=S.gens();unit=S.constant(1);nil=S.constant(0)

def product_series(x,y,N):
    return [sum((x[k]*y[n-k] for k in range(max(0,n-len(y)+1),min(n,len(x)-1)+1)),nil) for n in range(N+1)]
def power(x,p,N):
    y=[unit];p=fmpq(p.numerator,p.denominator)
    for n in range(1,N+1):
        y.append(sum((x[k]*y[n-k]*((p+1)*k-n) for k in range(1,min(n,len(x)-1)+1)),nil)/n)
    return y
def logarithm(x,N):
    y=[nil]
    for n in range(1,N+1):
        v=x[n]*n if n<len(x) else nil
        y.append((v-sum((k*y[k]*x[n-k] for k in range(max(1,n-len(x)+1),n)),nil))/n)
    return y

def generator(g,N,slope=1):
    aa,cc,bb=g
    def perturb(z):
        a,b,c=z
        return (2*(aa*(a+c)+cc*c),2*(aa*c+cc*(b+c)),2*(cc*(a+c)+bb*c),2*(cc*c+bb*(b+c)))
    P,O=perturb(src[:3]),perturb(src[3:])
    Q0=tuple((1-slope)*a+slope*b for a,b in zip(P,O))
    def det(X):return [unit,-X[0]-X[3],X[0]*X[3]-X[1]*X[2]]
    db,do=det(P),det(O);dtilt=det(Q0)
    tr=[2*unit,-P[0]-P[3]-Q0[0]-Q0[3],Q0[0]*P[3]+Q0[3]*P[0]-Q0[1]*P[2]-Q0[2]*P[1]]
    sq=power(product_series(db,dtilt,4),Q(1,2),N)
    y=[(2*x+(tr[i] if i<len(tr) else nil))/4 for i,x in enumerate(sq)]
    assert y[0]==unit
    delta=[a-b for a,b in zip(logarithm(db,N),logarithm(y,N))]
    tilted=product_series(power(db,Q(-3,2),N),power(do,Q(-7,2),N),N)
    return product_series(tilted,delta,N)

@cache
def pole_weights(N):
    # [t^-2](1-((t+t^-1)/2)^2)^j=-binom(2j,j-1)/4^j.
    # generator returns the negative of the angle-dependent source, hence plus.
    w=[]
    for i in range(N+1):
        d=[Q(1)]
        for j in range(N+1):
            if i==j:continue
            e=[Q()]*(len(d)+1)
            for k,a in enumerate(d):e[k]-=a*j/(i-j);e[k+1]+=a/(i-j)
            d=e
        w.append(sum((d[j]*Q(comb(2*j,j-1),4**j) for j in range(1,N+1)),Q()))
    return w

def pole_generator(g,N):
    res=[nil]*(N+1)
    for slope,w in enumerate(pole_weights(N)):
        if not slope or not w:continue
        F=generator(g,N,slope);c=fmpq(w.numerator,w.denominator)
        res=[a+c*b for a,b in zip(res,F)]
    return res
@cache
def pair_moments(counts):
    if not any(counts):return {(0,)*6:1}
    counts=list(counts);i=next(i for i,v in enumerate(counts) if v);counts[i]-=1
    z=Counter()
    for j,m in enumerate(counts):
        if not m:continue
        counts[j]-=1
        for key,v in pair_moments(tuple(counts)).items():
            a=list(key);a[((0,1,2),(1,3,4),(2,4,5))[i][j]]+=1;z[tuple(a)]+=m*v
        counts[j]+=1
    return dict(z)
@cache
def dim_wick(d,pairs,g):
    if not pairs:return 1
    (i,j),*rest=pairs
    z=d*g[i][j]*dim_wick(d,tuple(rest),g)
    for (x,y),m in Counter(rest).items():
        rem=list(rest);rem.remove((x,y))
        for b,c in ((x,y),(y,x)):
            z+=m*g[i][b]*dim_wick(d,ordered(rem+[(j,c)]),g)
    return z
def cov3(g):
    a,c,b=g
    return ((a,c,-a-c),(c,b,-b-c),(-a-c,-b-c,a+b+2*c))
@cache
def w_ang(j,pole=False):
    if not j:return Q()
    from A0013_angular_transfer import legendre_int,log_multiplier
    total=Q()
    for ell in range(2,2*j+1,2):
        L=legendre_int(ell)
        c=Q(2*ell+1,2**ell)*sum(Q(v*comb(j,i)*(-1)**i,ell-2*h+2*i+1) for h,v in enumerate(L) for i in range(j+1))
        angular=sum((Q(v*comb(ell-2*h,(ell-2*h)//2+1),2**(2*ell-2*h)) for h,v in enumerate(L) if ell-2*h>=2),Q()) if pole else 1-Q(L[-1],2**ell)
        total+=log_multiplier(ell)*c*angular
    return total

AX=((0,0),(0,1),(0,2),(1,1),(1,2),(2,2))
@cache
def tensor_split(exps,pole=False):
    # Expand B_i=T2_i+(v.z_i)^2, O_i=T5_i+U_i-(v.z_i)^2.
    start={((),(),(),(0,0,0)):1}
    for id,e in enumerate(exps):
        i=id%3;key=(i,i)
        for _ in range(e):
            dest=Counter()
            for (t2,t5,u,pows),v in start.items():
                z=list(pows);z[i]+=2
                dest[t2,t5,u,tuple(z)]+=v*(1 if id<3 else -1)
                if id<3:dest[ordered(t2+(key,)),t5,u,pows]+=v
                else:
                    dest[t2,ordered(t5+(key,)),u,pows]+=v
                    dest[t2,t5,ordered(u+(key,)),pows]+=v
            start=dest
    res=Counter()
    for (t2,t5,u,pows),v in start.items():
        m=sum(pows)//2
        if not m:continue
        factor=v*w_ang(m,pole)/rising2(2,m)
        for key,k in pair_moments(pows).items():
            up=tuple(pair for pair,n in zip(AX,key) for _ in range(n))
            res[t2,t5,ordered(u+up)]+=factor*k
    return {k:v for k,v in res.items() if v}

def angular(exps,g,pole=False):
    g=cov3(g)
    return sum((v*dim_wick(2,t,g)*dim_wick(5,o,g)*dim_wick(3,u,g) for (t,o,u),v in tensor_split(exps,pole).items()),Q())

def pyq(x):return Q(int(x.numerator),int(x.denominator))
def coefficient(P,exps):
    val=P[sum(exps)][tuple(exps)]
    return pyq(val)*prod(fact(e) for e in exps)

def tests():
    controls();t=perf_counter()
    cases=[(1,0,0,0,0,0),(0,0,0,0,1,0),(1,0,0,0,1,0),(1,1,1,0,0,0),(1,1,0,0,2,0),
           (2,0,0,1,1,1),(1,2,0,0,2,1),(2,1,1,0,2,1)]
    result=[]
    for g in [(3,1,4),(5,-2,2),(2,0,3)]:
        for pole,build in ((False,generator),(True,pole_generator)):
            tab=build(g,7)
            for key in cases:
                x=coefficient(tab,key);y=angular(key,g,pole);assert x==y,(g,key,x,y,pole)
                result.append([g,key,str(x),'simple pole' if pole else 'orientation difference'])
    return dict(comparisons=result,seconds=perf_counter()-t)
if __name__=='__main__':print(json.dumps(tests(),indent=2))
