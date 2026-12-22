"""Image in the joint Ward coinvariants of the finite charged-hard multiplet for the eight exact neutral Killing parameters."""
from clebsch_killing_algebra import BAS,RHO,hc,G,vec,sums,clean,rr,U,V,theta,lift_cov,ct,positive,compress,kernels
from nine_ward_return import can,flat,massless
from fractions import Fraction as Q
from collections import defaultdict,Counter
from functools import cache
from itertools import product
import sys
MASK=(0,1,2,4,8,15,16,31)
def spinors(eta):
    rotor={1<<(5+i)|1<<9:Q(x,2) for i,x in enumerate(eta) if x}
    return [sums((1,BAS[m]),(-1,G['slash'](rotor,BAS[m]))) for m in MASK]
def slash(k,e):return sums(*((a,G['gamma'](i,e)) for i,a in enumerate(k) if a))
def actions(k,state,E):
    @cache
    def f(mask):
        if not mask:return can(k,state)
        j=mask.bit_length()-1
        z=f(mask^(1<<j))
        if not flat(z):return (0,({},{})) if z[0] else (1,{})
        return can(k,G['charge'](vec(k),E[j],z))
    return [flat(f(m)) for m in range(1<<len(E))]
def combine(A,B,n):
    z=defaultdict(Q);live=0
    for m,a in enumerate(A):
        b=B[((1<<n)-1)^m]
        if not a or not b:continue
        sg=1;par=0
        for i in range(n):
            if m>>i&1:par^=1
            elif par:sg=-sg
        live+=1
        for x,v in a.items():
            for y,w in b.items():z[x,y]+=sg*v*w
    return clean(z),live
def check(j,t,o=0):
    tar=rr[j//2];eta=tuple(a+t*b for a,b in zip(tar,rr[1-j//2]))
    E=spinors(eta);kb,ks=hc.geom()[8+o],hc.geom()[9-o]
    cols=[{(l,m):v for l,k in enumerate((kb,ks)) for m,v in slash(k,e).items()} for e in E]
    ns=kernels(compress(cols,[]),len(E));redundant={max(x) for x in ns};ids=[i for i in range(len(E)) if i not in redundant]
    assert not ns or all(len(set(v)&redundant)==1 for v in ns)
    E=[E[i] for i in ids]
    # The total even translation is zero on these two charge momenta.
    kt=tuple(a+b for a,b in zip(kb,ks))
    for e,g in product(E,E):assert not G['bil'](e,slash(kt,g))
    cb=positive(o,U[j],(0,0,0,0));weak=ct.exterior({1<<i:x for i,x in enumerate(V[j]) if x},ct.exterior(lift_cov(ks,theta[j//2]),lift_cov(ks,tar)))
    y=sums((-Q(1,8),weak))
    A=actions(kb,(0,({},cb)),E);B=actions(ks,(0,({},y)),E);z,live=combine(A,B,len(E))
    print('axis,slope,orientation',j,t,o,'independent Killing charges',len(E),'basis',[MASK[i] for i in ids],'live tensor splits',live,'final components',len(z),'sectors',dict(Counter((x[0],y[0]) for x,y in z)),'first',next(iter(z.items()),None),flush=True)
    return z
if __name__=='__main__':
    if '--all' in sys.argv:
        for j,t,o in product(range(4),(0,1,-1,2),range(2)):check(j,t,o)
    else:check(*map(int,sys.argv[1:]))

