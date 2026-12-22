"""Unreduced flat-frame D,V source contractions for the projected component rule.
Return D/i and V of Michishita B.8,C.9. Ordered tensor slots use unit frame.
The short Fierz forms are independent strict-only controls."""
from functools import cache
from itertools import combinations,product
from math import prod,factorial
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
import json
import numpy as np
from physical_gravitino_cut import G,SIG,EYE

def bilinears(extra,seed):
    n=11+extra
    sig=SIG+(1,)*extra
    # Monomial matrices are represented by their action on column basis vectors.
    c=32 if extra==0 else 64*2**extra
    eye=np.arange(c)
    if extra==0:
        def gen(i,j):
            k=int(np.nonzero(G[i][:,j])[0][0])
            return k,int(G[i][k,j])
    else:
        def gen(i,j):
            q=2**extra
            b,l=divmod(j,2*q); s,m=divmod(l,q)
            if i<11:
                k=int(np.nonzero(G[i][:,b])[0][0])
                return (2*k+s)*q+m,int(G[i][k,b])*(-1)**s
            bit=1<<(i-11)
            return (2*b+1-s)*q+(m^bit),(-1)**((m&(bit-1)).bit_count())
    perms=[];sgns=[]
    for i in range(n):
        tmp=[gen(i,j) for j in eye]
        perms.append(np.array([v[0] for v in tmp]));sgns.append(np.array([v[1] for v in tmp]))
    w=(eye*seed+(eye//3)*7+3)%13-6
    z=(eye*5+(eye//5)*seed+4)%11-5
    if extra:
        w=w*(((eye//2**extra)%2)==0);z=z*(((eye//2**extra)%2)==0)
    # In the strict frame B is the product of the five negative gammas.
    B=EYE
    for i in range(5,10):
        B=B@G[i]
    if extra:
        B=np.kron(B,np.kron(np.diag([1,-1]),np.eye(2**extra,dtype=np.int64)))
    bar=w@B
    @cache
    def sorted_value(I,which):
        ix=eye.copy();sg=np.ones(c,dtype=np.int64)
        for j in I[::-1]:
            sg*=sgns[j][ix];ix=perms[j][ix]
        return int((bar[ix]*sg)@(z if which else w))
    def at(I,which=0):
        if len(set(I))<len(I): return 0
        s=(-1)**sum(u>v for i,u in enumerate(I) for v in I[i+1:])
        return s*sorted_value(tuple(sorted(I)),which)
    def contractions(left,right,h,which=0):
        # The -1 placeholder expands to the ordered block of h contracted dummies.
        ans=0
        for I in combinations(range(n),h):
            A=tuple(j for i in left for j in (I if i==-1 else (i,)))
            B=tuple(j for i in right for j in (I if i==-1 else (i,)))
            ans+=prod(sig[j] for j in I)*at(A)*at(B,which)
        return factorial(h)*ans
    return sig,at,contractions

def sourceD(data,a,b,m,reduced=False):
    s,at,C=data
    def zz(a,b):
        def t(L,R,h=0):return C(L,R,h,1)
        d=int(m==a);sm=s[m]
        if reduced:
            return (-6*d*t((-1,),(b,-1),1)-3*sm*t((m,),(a,b))+
                    2*sm*t((a,b),(m,))+12*sm*t((m,a),(b,)))
        return (F(17,2)*sm*t((-1,),(a,b,-1,m),1)-F(61,2)*sm*t((m,),(a,b))+
              sm*t((a,),(b,m))-31*d*t((b,),())-31*d*t((-1,),(b,-1),1)
              -F(11,4)*sm*t((-1,),(a,b,-1,m),2)+F(7,2)*sm*t((-1,m),(a,b,-1),1)
              +F(19,2)*sm*t((a,b),(m,))+5*sm*t((a,-1),(b,-1,m),1)
              -97*sm*t((a,m),(b,))-F(19,2)*d*t((-1,),(b,-1),2)
              +17*d*t((b,-1),(-1,),1)+F(1,24)*sm*t((a,-1),(b,-1,m),4)
              -F(5,6)*sm*t((a,-1,m),(b,-1),3)+F(17,240)*sm*t((-1,),(a,b,-1,m),5)
              -F(13,48)*sm*t((-1,m),(a,b,-1),4)-F(11,4)*sm*t((a,b,-1,m),(-1,),2)
              +F(7,12)*sm*t((a,b,-1),(-1,m),3)-F(7,120)*d*t((-1,),(b,-1),5)
              -F(7,24)*d*t((b,-1),(-1,),4))
    return -F(zz(a,b)-zz(b,a),2*(288 if reduced else 12*576))

def sourceV(data,a,b,c,d,reduced=False):
    s,at,C=data
    def zz(a,b,c,d):
        def t(L,R,h=0):return C(L,R,h)
        db=int(d==b);da=int(c==a)*db;f=s[c]*s[d]
        if reduced:
            return (3*da*t((-1,),(-1,),1)-6*db*s[c]*t((a,),(c,))+
                    f*t((c,d),(a,b))-6*f*t((c,a),(d,b)))
        return (-31*da*t((-1,),(-1,),1)+F(19,2)*da*t((-1,),(-1,),2)
                -F(7,120)*da*t((-1,),(-1,),5)-6*f*t((c,d),(a,b))
                +92*f*t((c,a),(d,b))+F(2,3)*f*t((c,-1,a),(d,-1,b),3)
                +124*db*s[c]*t((a,),(c,))-14*f*t((-1,),(-1,c,d,a,b),1)
                -4*db*s[c]*t((-1,a),(-1,c),1)+7*f*t((-1,),(-1,c,d,a,b),2)
                -F(5,3)*f*t((-1,c,d),(-1,a,b),3)
                +F(7,6)*db*s[c]*t((-1,a),(-1,c),4))
    val=zz(a,b,c,d)-zz(b,a,c,d)-zz(a,b,d,c)+zz(b,a,d,c)
    return F(val,4*576*(1 if reduced else -48))

def main():
    data={}
    for n in (0,2):
        d=bilinears(n,7)
        ds=[(0,2,0),(0,2,6),(6,7,7)]
        vs=[(0,2,0,2),(0,2,0,6),(0,2,6,7)]
        if n:
            ds.append((11,12,6));vs.append((11,12,0,2))
        D=[(sourceD(d,*x),sourceD(d,*x,reduced=True)) for x in ds]
        V=[(sourceV(d,*x),sourceV(d,*x,reduced=True)) for x in vs]
        if not n:
            assert all(u==v for u,v in D+V),(D,V)
        else:
            assert any(u!=v for u,v in D) and any(u!=v for u,v in V)
        data[str(n)]=dict(D=[[str(i) for i in Z] for Z in D],
                          V=[[str(i) for i in Z] for Z in V])
    print(json.dumps(dict(script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                          unshortened_vs_strict=data),indent=2))
if __name__=='__main__':
    main()
