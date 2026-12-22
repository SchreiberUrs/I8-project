"""Projected open-algebra E and supersymmetry FP vertex controls in a strict split frame."""
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import factorial as fac,prod
from hashlib import sha256
from pathlib import Path
import numpy as np
import json
from A0005_open_vertices import bilinears
from physical_gravitino_cut import G,SIG,EYE,antisym,slash,dot

def kinetic_source():
    sig,J,_=bilinears(0,7)
    ix=np.arange(32,dtype=np.int64)
    q=(ix*5+ix//2)%11-4
    h=(ix*3+ix//3)%7-3
    C=EYE
    for j in range(5,10):
        C=C@G[j]
    def value(m,n,left,right):
        @cache
        def W(blocks):
            v=C@right
            for block in blocks[::-1]:
                v=antisym(block)@v
            return int(left@v)
        def term(rank,pre,before=(),after=()):
            if len(set(pre))<len(pre):
                return 0
            total=0
            for I in combinations([i for i in range(11) if i not in pre],rank-len(pre)):
                allinds=pre+I
                c=J(allinds)*prod(sig[i] for i in allinds)
                if c:
                    total+=c*W(before+((I,) if I else ())+after)
            return fac(rank-len(pre))*total
        sm,sn=sig[m],sig[n];g=sm*int(m==n)
        e1=(-F(5,12)*(sn*term(1,(m,),after=((n,),))+sm*term(1,(n,),before=((m,),)))
             +F(3,2)*g*term(1,())+F(29,144)*sm*sn*term(1,(),((m,),),((n,),)))
        e2=(F(7,2)*term(2,(m,n))-F(1,4)*g*term(2,())
             +F(1,3)*sm*term(2,(n,),before=((m,),))-F(1,3)*sn*term(2,(m,),after=((n,),))
             +F(7,144)*sm*sn*term(2,(),((m,),),((n,),)))
        e5=(-term(5,(m,n))-F(1,12)*sn*term(5,(m,),after=((n,),))
             -F(1,12)*sm*term(5,(n,),before=((m,),))
             +F(1,144)*sm*sn*term(5,(),((m,),),((n,),)))
        return (e1+e2/2+e5/24)/16
    results=[]
    for m,n in [(0,0),(0,6),(3,4)]:
        l=value(m,n,q,h);r=value(n,m,h,q)
        assert l==r and l!=0
        results.append(str(l))
    # Gauge shift on a single vector component q* -> q* + div^dagger bar w.
    q2=value(0,0,q,q);h2=value(0,0,h,h);cross=value(0,0,q,h)
    assert value(0,0,q+h,q+h)==q2+2*cross+h2
    return results,str(cross)

def ghost_loop():
    p=(1,1,0,0,0,0,0,0,0,0,0)
    u=(0,0,1,0,0,1,0,0,0,0,0)
    v=(0,0,1,0,0,-1,0,0,0,0,0)
    assert dot(u,u)==dot(v,v)==dot(u,p)==dot(v,p)==0
    # p and -p enter the two linear connections; the interaction has P on both ends.
    m=slash(u)@slash(p)
    n=-slash(v)@slash(p)
    raw=int(np.trace(m@n))
    assert raw==32*dot(u,v)*dot(p,p)
    # Two 1/4 spin-connections, transverse tensor bubble.
    ratio=-F(raw,16)*F(dot(u,v)*dot(p,p),4*10)
    assert ratio==-F(1,20)*(dot(u,v)*dot(p,p))**2
    return dict(projected_gamma_trace=raw,ordered_trace_over_massless_bubble=str(ratio),
                general_trace_coefficient='-1/20 times (u.v)^2 (p^2)^2',
                labelled_commuting_FP_log_coefficient='+1/20 times (u.v)^2 (p^2)^2')

def main():
    v,c=kinetic_source()
    print(json.dumps(dict(script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
          E_swap_controls=v,gauge_fermion_mixed_term_before_factor_two=c,
          commuting_spinor_loop=ghost_loop()),indent=2))
if __name__=='__main__':
    main()
