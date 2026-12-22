"""Genuine cubic master-defect / Pauli spin crossing within seven physical waves.
Component selection and stripped spin conventions are described in REPORT-A-0006.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations,permutations,product
from math import comb,factorial as fac,prod
import json,time
from A0006_seven_markings import frame,spectator,sl,dot,nullbasis,G,SIG,EYE,np
from A0006_benchmark import controls,memory
from A0004_tensor import rising,radial
from physical_gravitino_cut import antisym,ZERO
from flint import fmpz_mpoly_ctx

def sign(t): return (-1)**sum(i>j for a,i in enumerate(t) for j in t[a+1:])
def spin():
    blade=(4,7,8,10)
    def R(m):
        return SIG[m]*antisym(blade+(m,))+(2*(-1)**blade.index(m)*antisym(tuple(x for x in blade if x!=m)) if m in blade else ZERO)
    def pauli(r,n):
        rem=tuple(x for x in blade if x not in (r,n))
        return antisym((r,)+blade+(n,))+(SIG[r]*SIG[n]*sign((r,)+rem+(n,))*antisym(rem)
                                    if r in blade and n in blade and r!=n else ZERO)
    coeff=[]
    for n in range(11):
        word=sum((-SIG[r]*R(m)@antisym((m,r))@pauli(r,n)
                  for m,r in product(range(11),repeat=2)),ZERO)
        c=int(np.trace(word@G[n]))*SIG[n]//32
        assert np.array_equal(word,c*G[n]);coeff.append(c)
    assert coeff==[-3 if i in blade else 12 for i in range(11)]
    u=spectator(6);bar=sl(nullbasis(0))@sl(nullbasis(1))@(np.arange(32)%5-2)
    for i in range(5,10):bar=bar@G[i]
    chi=sl(frame()[1][-1])@sl(u)@(np.arange(32)*7%13-6)
    value=sum(c*SIG[n]*u[n]*int(bar@G[n]@chi) for n,c in enumerate(coeff))
    assert value and not np.any(sl(u)@chi)
    return coeff,value

@cache
def weight(a,b,c):
    # (B+C)^2 * ((A+C)(A+B)+2A^2), grouped in path-sum powers.
    out=Q(0)
    for i in range(3):
        for extra,coef in [((2,0,0),3),((1,1,0),1),((1,0,1),1),((0,1,1),1)]:
            s=extra[0];t=extra[1]+i;v=extra[2]+2-i
            out+=comb(2,i)*coef*rising(a,s)*rising(b,t)*rising(c,v)*radial(41,a+s,b+t,c+v)
    return out

def integrate():
    ctx=fmpz_mpoly_ctx.get(('k','kp','l','lp','m','mq'))
    k,alpha,l,beta,m,gamma=ctx.gens();A=k+alpha;B=l+beta;C=m+gamma;U=A*B+A*C+B*C
    D1=(alpha+gamma,gamma);D2=(gamma,beta+gamma)
    def forest(s,t):
        def pair(v,w):return 2*s*v[1]*w[1]+(t-s)*(v[0]*w[1]+v[1]*w[0])
        return 2*U*(s*beta+t*gamma)-(B+C)*pair(D1,D1)-(A+C)*pair(D2,D2)+2*C*pair(D1,D2)
    f1,f2=forest(1,0),forest(0,1)
    coef=[];sizes=[]
    facts=[fac(j) for j in range(12)]
    for j in range(11):
        controls()
        poly=f1**j*f2**(10-j)
        tab=defaultdict(int)
        for exp,n in poly.terms():
            a=3+exp[0]+exp[1];b=2+exp[2]+exp[3];c=2+exp[4]+exp[5]
            assert a+b+c==37
            tab[a,b,c]+=int(n)*facts[exp[0]+1]*prod(facts[k] for k in exp[1:])
        coef.append(Q(comb(10,j),32*2**10*fac(10))*sum(x*weight(*z) for z,x in tab.items()))
        sizes.append(len(poly))
    return coef,sizes

def evaluate():
    start=time.perf_counter_ns();cpu=time.process_time_ns();C,sizes=integrate();coeff,spinread=spin()
    p,dp=frame();u=[spectator(i) for i in range(6)]
    @cache
    def D(I):
        if not I:return Q(1)
        out=Q(0)
        for s in range(1,len(I)+1):
            for A in combinations(I,s):
                l=Q((-1)**(s+1),2)*sum(prod(dot(u[i],u[j]) for i,j in zip(v,v[1:]+v[:1]))
                                            for v in permutations(A))
                out+=l*D(tuple(i for i in I if i not in A))
        return out/len(I)
    def mass(I):
        return 2*dot(tuple(sum(p[k][j] for k in I) for j in range(11)),
                     tuple(sum(dp[k][j] for k in I) for j in range(11)))
    total=Q(0);values=[]
    for s in (2,3,4):
        for I in combinations(range(6),s):
            J=tuple(i for i in range(6) if i not in I)
            a,b=mass(I),mass(J)
            v=D(I)*D(J)*sum(x*a**j*b**(10-j) for j,x in enumerate(C))
            total+=v;values.append(v)
    # Numerical conventions: one fixed barred CS orientation and three-form
    # incidence on each path, no cubic phases or endpoint permutation weights.
    # q=-2 epsilon supplies the finite factor -2.
    assert total and len(values)==50
    return dict(spin_word=coeff,spinor_read=spinread,normal_order=11,polynomial_coefficients=list(map(str,C)),
                parametric_records=sizes,packet_splits=len(values),nonzero_splits=sum(bool(v) for v in values),
                fixed_incidence_finite=str(-2*spinread*total),wall_ns=time.perf_counter_ns()-start,
                cpu_ns=time.process_time_ns()-cpu,peak_RSS_bytes=memory())
if __name__=='__main__':print(json.dumps(evaluate(),indent=2))
