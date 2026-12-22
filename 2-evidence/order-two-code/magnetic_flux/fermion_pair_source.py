"""Amputated bosonic currents from two coordinate gravitini on the flat body.

Only the minimally covariant RS density and the Pauli term contribute to
these cubic variations. The part linear in contorsion of scalar curvature
is a divergence for every metric. Its quadratic remainder has four fermions.
"""
from component_laws import *
from component_closure import word
from metric_flux import d,sign
from functools import cache

def currents(W,psi):
    p=by_leg(psi);active=tuple(p)
    @cache
    def read(i,indices,j):
        return bil(W,p[i],indices,p[j])
    @cache
    def der(i,indices,j,b):
        dp={k:v for k,x in p[j].items() if (v:=W.d(b,x))}
        return bil(W,p[i],indices,dp)
    h=[];trace=[]
    # The linearized inverse at each of the three tangent slots and the volume.
    for i in active:
        for j in active:
            for a,b,c in permutations(range(11),3):
                abc=(a,b,c)
                if j==c:
                    v=der(i,abc,j,b)
                    if v:
                        h.append(((a,i),scale(v,-1)))
                        if i==a:trace.append(v)
                if i==a and j==c:
                    h.extend(((b,k),scale(v,-1)) for k in range(11) if (v:=der(i,abc,j,k)))
                if i==a:
                    v=der(i,abc,j,b)
                    if v:h.append(((c,j),scale(v,-1)))
    tr=add(*trace)
    if tr:h.extend(((a,a),tr) for a in range(11))
    for b in range(11):
        for a,c in pairs:
            H=[]
            for i in active:
                for j in active:
                    if len({i,b,j})!=3:continue
                    indices,z=word((i,b,j,a,c))
                    if v:=read(i,indices,j):H.append(scale(v,Q(z,2)))
            B=add(*H)
            if not B:continue
            # Coefficient of delta omega_(b;ac), then integrate off delta e.
            terms=[(c,b,a,ETA[a]),(b,c,a,-ETA[a]),(b,a,c,ETA[c]),
                   (a,b,c,-ETA[c]),(a,c,b,-ETA[b]),(c,a,b,ETA[b])]
            for mu,e,n,sg in terms:
                v=W.d(mu,B)
                if v:h.append(((e,n),scale(v,Q(-sg,2))))
    eh={k:im(W,v,Q(-1,2)) for k,v in total(h).items()}
    H={}
    for I in combinations(range(11),4):
        m=sum(1<<i for i in I);n=2047^m
        x=add(*(read(a,(a,)+I+(b,),b) for a in active for b in active if a!=b))
        y=add(*(scale(read(a,(b,c),z),sgn((a,b,c,z))*ETA[a]*ETA[z])
                for a,b,c,z in permutations(I) if a in p and z in p))
        v=im(W,add(scale(x,Q(1,8)),scale(y,Q(1,16))),sign(m,n))
        if v:H[n]=v
    E={2047^m:scale(v,-sign(2047^m,m)) for m,v in d(W,H).items()}
    return eh,E
