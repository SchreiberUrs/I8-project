"""Verify the symplectic adjoint relation on all physical components over Q."""
from clebsch_killing_volume import actions,combine,spinors,hc,positive,RHO
from clebsch_killing_algebra import spin
from clebsch_killing_lift_rank import cov,free
from functools import cache
from itertools import product
from time import monotonic
import sys
@cache
def halves(o,j,b,t):
    r,s=RHO;eta=tuple(a+t*c for a,c in zip(r,s))
    E=spinors(eta)+[spin({5:1,10:1})]
    k=hc.geom()[(8+o) if b else (9-o)]
    if b:field=({},positive(o,cov(j),(0,0,0,0)))
    else:
        h,c=free(o,cov(j),cov(0),r)
        h={(i,l):h.get(tuple(sorted((i,l))),0) for i in range(11) for l in range(11) if h.get(tuple(sorted((i,l))),0)}
        field=(h,c)
    return actions(k,(0,field),E)
def volume(o,u,v,t):
    z,_=combine(halves(o,u,True,t),halves(o,v,False,t),9)
    if o:z={(y,x):a for (x,y),a in z.items()}
    return z
def run(t):
    st=monotonic();sizes=[]
    for u,v in product(range(4),repeat=2):
        a=volume(1,u,v,t)
        b=volume(0,(v+2)%4,(u+2)%4,t)
        sign=1 if (u<2)==(v<2) else -1
        assert a=={k:sign*256*x for k,x in b.items()},(t,u,v)
        sizes.append(len(a))
    print('slope',t,'full rational adjoint identities',len(sizes),'component counts',sizes,'seconds',round(monotonic()-st,1),flush=True)
if __name__=='__main__':run(int(sys.argv[1]) if len(sys.argv)>1 else 1)

