"""A seven-graviton sharp-gauge two-CS term with seven separate metric Hessians.
All marks on one theta path, all 7! orders, angular tensor integration and UV pole.
The derivative-index metric term on each F^2 and the identity summand of G_A
are retained. Both CS derivative slots are in a fixed two-plane orthogonal to
the four-plane of the momenta and to the five-dimensional polarization screen.
"""
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import combinations
from math import factorial,prod
from pathlib import Path
import json,time,sys
from A0004_vacuum import half_gamma
from A0006_benchmark import controls,memory
from A0006_seven_markings import frame,sl,dot,nullbasis,G,EYE,np
from flint import fmpz_mpoly_ctx

C=fmpz_mpoly_ctx.get(('e0','e1','f0','f1'))
V=C.gens();one=V[0]**0;zero=one*0
def screen(i):
    b=i+1;d=2*i-3;t=(i%4)-2
    s=-b*d-t*t
    z=[0]*11
    for j,a,c in ((2,1,s),(3,b,d)):
        z[j]=a+c;z[j+5]=a-c
    z[10]=2*t
    return tuple(z)
def common_spin():
    p,dp=frame()
    u=[screen(i) for i in range(7)];v=u[-1]
    bar=sl(nullbasis(0))@sl(nullbasis(1))@(np.arange(32)%5-2)
    B=EYE
    for j in range(5,10):B=B@G[j]
    bar=bar@B
    chi=sl(dp[-1])@sl(v)@(np.arange(32)*7%13-6)
    vectors=[i for i in u[:6] for _ in range(2)]+[v,None]
    @cache
    def haf(mask):
        if not mask:return 1
        bit=mask&-mask;i=bit.bit_length()-1
        return sum((int(bar@sl(vectors[i])@chi) if vectors[j] is None else dot(vectors[i],vectors[j]))
                   *haf(mask^bit^(1<<j)) for j in range(i+1,14) if mask>>j&1)
    h=haf((1<<14)-1)
    assert h and all(dot(j,j)==0 for j in u)
    # normalized angular measure; radial UV period with the single l bubble.
    return h*(-1680)*2*half_gamma(-4)*half_gamma(4)**2/(4*10*2*half_gamma(5)*factorial(8))

def sums():
    p,dp=frame();out={}
    for mask in range(128):
        q=[sum(p[i][a]+dp[i][a] for i in range(7) if mask>>i&1) for a in range(11)]
        coeff=[(q[0]+q[5])//2,(q[1]+q[6])//2,(q[0]-q[5])//2,(q[1]-q[6])//2]
        assert 4*(coeff[0]*coeff[2]+coeff[1]*coeff[3])==dot(q,q)
        out[mask]=(-2*sum(t*e for t,e in zip(coeff,V)),-dot(q,q))
    return out
def mean(f):
    val=Q(0)
    for exp,coeff in f.terms():
        i,j,k,l=map(int,exp)
        if i==k and j==l:
            # e0.f0=e1.f1=2; sixteen other k's from CS E and the screens.
            r=8+i+j
            val+=Q(int(coeff)*2**(i+j)*factorial(i)*factorial(j),prod(11+2*a for a in range(r)))
    return val
def compute(top,cap=20):
    data=sums();D={0:[one]+[zero]*cap};rad=common_spin();stats=[]
    for size in range(1,8):
        start=time.perf_counter_ns()
        masks=[m for m in range(1,128) if m.bit_count()==size and m&~top==0]
        if not masks:break
        nxt={}
        for m in masks:
            controls()
            h,q=data[m];base=[D[m^(1<<i)] for i in range(7) if m>>i&1]
            coeff=[]
            for r in range(cap+1):
                z=sum((x[r] for x in base),zero)
                if r:z+=h*coeff[-1]
                if r>=2:z+=q*coeff[-2]
                coeff.append(z)
            nxt[m]=coeff
        D=nxt
        stats.append([size,len(masks),sum(len(p) for arr in D.values() for p in arr),time.perf_counter_ns()-start,memory()])
    pol=D[top][cap]
    return dict(mask=top,degree=cap,orderings=factorial(top.bit_count()),
                final_terms=len(pol),angular=str(mean(pol)),period=str(rad*mean(pol)),stages=stats)

if __name__=='__main__':
    top=int(sys.argv[1]) if len(sys.argv)>1 else 127
    print(json.dumps(compute(top),indent=2))

