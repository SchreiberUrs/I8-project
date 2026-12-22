"""The zero-momentum frame variation of the polarized quartic flux density."""
from quartic_flux_contact import *
from math import factorial

def change_oneform(v,h):
    return tuple(-sum((x*v[b] for (i,b),x in h.items() if a==i),Q()) for a in range(11))

def change_form(F,h):
    out=defaultdict(Q)
    for m,x in F.items():
        for b in axes(m):
            smaller=m^(1<<b)
            for (a,i),y in h.items():
                if i!=b or smaller&(1<<a):continue
                sg=sign(1<<b,smaller)*sign(1<<a,smaller)
                out[smaller|(1<<a)]-=sg*x*y
    return {m:x for m,x in out.items() if x}

def varied_weight(d,delta,exps):
    value=Q()
    for j,n in enumerate(exps):
        if n:value+=n*delta[j]*prod(x**(m-int(j==i)) for i,(x,m) in enumerate(zip(d,exps)))
    return value

def density_variation(k,F,h,r=2,lam_over_t=Q(1)):
    k,F=tuple(k),tuple(F)
    trace=sum((v for (a,b),v in h.items() if a==b),Q())
    z=trace*vertex(k,F,r,lam_over_t)
    for i,form in enumerate(F):
        change=change_form(form,h)
        if change:z+=vertex(k,F[:i]+(change,)+F[i+1:],r,lam_over_t)
    dk=[change_oneform(v,h) for v in k]
    pairs=list(permutations(range(4),2))
    weight={(i,j):momenta_pair(k[i],k[j]) for i,j in pairs}
    delta={(i,j):momenta_pair(dk[i],k[j])+momenta_pair(k[i],dk[j]) for i,j in pairs}
    B={ij:currents(*(F[i] for i in ij)) for ij in combinations(range(4),2)}
    total=Q()
    for i,j,l,m in permutations(range(4)):
        slots=((i,j),(i,l),(i,m))
        dw=varied_weight([weight[a] for a in slots],[delta[a] for a in slots],(r-1,r,r))
        if dw:
            N=contract(B[tuple(sorted((i,j)))],B[tuple(sorted((l,m)))])
            total+=sum(N)*dw
    return z+total*lam_over_t**r*(Q(1) if r==1 else Q(3,10))/8

def h7_variation(k,F,h,r=2,lam_over_t=Q(1),indices=None):
    ks=tuple(k)+(tuple(-sum(v) for v in zip(*k)),)
    masks=(sum(1<<a for a in I) for I in combinations(range(11),4)) if indices is None else indices
    answer={}
    for m in masks:
        z=-sign(m,2047^m)*density_variation(ks,tuple(F)+({m:Q(1)},),h,r,lam_over_t)
        if z:answer[2047^m]=z
    return answer
