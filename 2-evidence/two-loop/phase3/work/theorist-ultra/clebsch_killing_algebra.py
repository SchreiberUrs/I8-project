"""Determine the constant and compensated Killing spinor seeds on the finite Clebsch spectra."""
from charged_killing_homotopy import spinor_old,screen_spin,fluxT,wedge,fields,hc,G,vec,sums,clean
from clebsch_pencil_physical import at,RHO,V,theta,U,lift_cov,ct,upper_pull,positive,rr
from charged_variable_lift import small_rref
from fractions import Fraction as Q
from itertools import product
from collections import Counter
from functools import cache
import json,sys
D=json.loads((hc.HERE/'clebsch-regular-detector.json').read_bytes())
BAS=[spinor_old(i) for i in range(32)]
def rmgrad(h,T):
    b=next(i for i,u in enumerate(h) if u);lam={j:a/h[b] for (i,j),a in T.items() if i==b}
    return sums((1,T),(-1,{(i,j):x*u for i,x in enumerate(h) if x for j,u in lam.items()})),lam
def kernels(d,n=32):
    M,piv=small_rref(d,n);free=[j for j in range(n) if j not in piv]
    return [{j:Q(1),**{p:-M[i][j] for i,p in enumerate(piv) if M[i][j]}} for j in free]
def compress(cols,base):
    keys=set().union(*cols);arr=[[Q(c.get(k,0)) for c in cols] for k in sorted(keys)]
    m,p=small_rref(base+arr,len(cols));return m[:len(p)]
def spin(v):return sums(*((a,BAS[m]) for m,a in v.items()))
@cache
def ward_neutral(h,Ctuple,m):
    C=dict(Ctuple);h=tuple(map(Q,h))
    return fluxT(wedge(h,C),BAS[m])
def equations(i):
    W=list(fields(D,i));R=[];C=[];qs={}
    for h,A in W:
        marks=tuple(sorted(A.items()))
        T=[ward_neutral(h,marks,m) for m in range(32)]
        ret=[rmgrad(h,z) for z in T]
        R=compress([v[0] for v in ret],R);C=compress(T,C)
        qs[marks]=[v[1] for v in ret]
    return W,kernels(C),kernels(R)
def total2(W,eps):
    deriv={};form={};source={}
    for i,(h,C) in enumerate(W):
        h=tuple(map(Q,h));F=wedge(h,C);rem,lam=rmgrad(h,fluxT(F,eps));assert not rem
        deriv[i]={m:-v for m,v in lam.items()};form[i]=F
    for i,j in product(range(9),repeat=2):
        key=(min(i//3,j//3),max(i//3,j//3),min(i%3,j%3),max(i%3,j%3))
        z=fluxT(form[i],deriv[j]);source[key]=sums((1,source.get(key,{})),(1,z))
    return deriv,source
def charged(img,eps,o=0):
    kb,ks=hc.geom()[8+o],hc.geom()[9-o];j,t=img;tar=RHO[j//2];eta=tuple(a+t*b for a,b in zip(tar,RHO[1-j//2]))
    rotor={1<<(5+i)|1<<9:Q(x,2) for i,x in enumerate(eta) if x}
    E=sums((1,eps),(-1,G['slash'](rotor,eps)))
    cb=positive(o,U[j],(0,0,0,0))
    c=ct.exterior({1<<i:x for i,x in enumerate(V[j]) if x},ct.exterior(lift_cov(ks,theta[j//2]),lift_cov(ks,tar)))
    y=sums((-Q(1,8),c))
    return [screen_spin(k,G['q_even'](vec(k),E,{},f)) for k,f in ((kb,cb),(ks,y))]
def main():
    for i in (0,37,124,184,213):
        W,c,r=equations(i);print('ensemble',i,'constant',c,'linear compensated',r,flush=True)
        for seed in r:
            L,S=total2(W,spin(seed));assert not any(S.values()),('second order',i,seed)
            print(' ',list(seed),'nonzero corrections',sum(map(bool,L.values())),end='')
        print(flush=True)
    for j in range(4):
        for t in (0,1,-2):
            a=[charged((j,t),spin(e)) for e in r]
            E=kernels(compress([x[0] for x in a],[]),len(r));corr=[sums(*((v,a[i][1]) for i,v in comb.items())) for comb in E]
            both=kernels(compress(corr,[]),len(E))
            print('axis and slope',j,t,'strong-killing',len(E),'both-killing',len(both),'degrees of individual variations',[(list(e),tuple(map(bool,img))) for e,img in zip(r,a)])
if __name__=='__main__':main()

