"""The nine-form two-loop spin-ghost exchange, every labelled ordering, at rational routed momenta."""
import argparse
from fractions import Fraction as Q
from functools import cache
from itertools import combinations,permutations
from math import factorial,lcm
from time import perf_counter

import numpy as np
from B8_nine_plane_d9 import fmpz_mat as M
from B18_flags import publish
from B18_replay import check_controls
from B19_curves import centre
from B19_upper_pairs import add,sc,dot,slash,mat,strength,DUAL
from B19_upper_ghost import BASIS,DUAL_FORM

I=tuple(tuple(int(i==j) for j in range(11)) for i in range(11))



def kin(p):
    # Nondegenerate rational normal source on e4+f4 and e10; the numerator
    # is always the strict 11-dimensional numerator. Denominators below are three times q_S.
    return 3*dot(p,p)+(p[4]+p[9])**2+2*p[10]**2


def prep():
    ps=centre(9)
    term=lambda *s:{tuple(s):1}
    p1=(2,3,4);p2=(7,8,9)
    waves=[term(*p1),term(*p1),term(*p2),term(*p2),
           term(2,8,9),term(3,7,9),term(2,7,10),term(3,8,10),{(2,7,10):2,(3,8,10):-1}]
    def w(a):
        return tuple(2*(int(i in a)-int(DUAL[i] in a)) for i in (4,2,3))
    charges=[]
    for ps0,form in zip(ps,waves):
        assert all(not ps0[DUAL[i]] for t in form for i in t)
        qs={w(x) for x in form};assert len(qs)==1;charges.append(qs.pop())
    assert list(map(sum,zip(*charges)))==[-4,0,0]
    flux=[M(mat(strength(p,v)).tolist()) for p,v in zip(ps,waves)]
    sums=[(0,)*11]
    for p in ps:sums.extend([add(v,p) for v in sums])
    assert not any(sums[-1])
    return ps,waves,sums,flux,charges


def arc(base,sgn,sums,flux,reverse):
    t=perf_counter();n=len(flux);H=[];den=[]
    S0=[M(slash(add(base,sc(sgn,p))).tolist()) for p in sums]
    d=[kin(add(base,sc(sgn,p))) for p in sums];assert all(d)
    checks=0;zeros=0
    for m in range(1<<n):
        if m%32==0:check_controls()
        if not m:
            H.append(S0[m]);den.append(d[m]);continue
        bits=[(i,m^(1<<i)) for i in range(n) if m>>i&1]
        D=lcm(*(den[q] for i,q in bits));r=M(32,32)
        for i,q in bits:
            if H[q].is_zero():continue
            r+=(H[q]*flux[i] if reverse else flux[i]*H[q])*(D//den[q])
        z=r*S0[m] if reverse else S0[m]*r
        if z.is_zero():zeros+=1
        H.append(z);den.append(D*d[m])
        # Literal fixed-order expansions in both directions on all 1-, 2-, and selected 3-subsets.
        if len(bits)<=2 or len(bits)==3 and m%7==0:
            common=abs(den[m]);v=M(32,32)
            for seq in permutations(j for j,u in bits):
                q=0;raw=S0[q];den0=d[q]
                for j in seq:
                    q|=1<<j
                    raw=raw*flux[j]*S0[q] if reverse else S0[q]*flux[j]*raw
                    den0*=d[q]
                assert common%den0==0
                v+=raw*(common//den0)
            assert v==z*(common//den[m]);checks+=1
    print('arc',int(reverse),zeros,checks,'seconds',round(perf_counter()-t,3),flush=True)
    return H,den,checks,zeros


def close(rad):
    # Apply every basis element and its Witt dual to a single 32x32 open arc.
    ep=np.array([mat(strength(rad,{t:1})) for t in BASIS],dtype=np.int64)
    dual=-ep[[j for j,s in DUAL_FORM]]*np.array([s for j,s in DUAL_FORM])[:,None,None]
    assert 165*int(abs(ep).max())*int(abs(dual).max())<2**62
    op=np.einsum('aiu,avj->ijuv',ep,dual,optimize=True).reshape(1024,1024)
    # Store equal integer coefficients by output and input. This also exposes
    # the independent Clifford trace check without densifying the large rationals.
    sparse=[[(int(i),int(row[i])) for i in np.flatnonzero(row)] for row in op]
    def sew(h,v):
        rr=v.entries();ll=h.transpose().entries()
        return sum(y*sum(c*rr[i] for i,c in row if rr[i]) for y,row in zip(ll,sparse) if y)
    virtual=[(M(x.tolist()),M(y.tolist())) for x,y in zip(ep,dual)]
    return sew,virtual,int(np.count_nonzero(op))


def run():
    t=perf_counter();ps,waves,sums,flux,charges=prep();n=len(ps)
    left=(2,-1,3,2,1,1,2,3,4,1,5)
    # Equal tangent components on this pair make the finite source particularly reproducible.
    rad=I[10];right=add(left,sc(-1,rad))
    assert kin(rad) and all(kin(add(z,sc(s,v))) for z,s in [(left,1),(right,-1)] for v in sums)
    L,ld,lc,lz=arc(left,1,sums,flux,False)
    R,rd,rc,rz=arc(right,-1,sums,flux,True)
    sew,virtual,nz=close(rad)
    by=[Q() for _ in range(n+1)];counts=[0]*(n+1);direct=[]
    first=(1<<n)-1
    for m,z in enumerate(L):
        if m%32==0:check_controls()
        complement=first^m;v=R[complement]
        if z.is_zero() or v.is_zero():continue
        k=int(sew(z,v));degree=m.bit_count();den=ld[m]*rd[complement]
        counts[degree]+=bool(k);by[degree]+=Q(k,den)
        if k and len(direct)<3 and degree not in [x[0] for x in direct]:
            # Brute force over all 165 three-form coordinates using four dense matrices in sequence.
            w=0
            for aa,bb in virtual:
                raw=aa*v*bb*z
                w+=sum(int(raw[i,i]) for i in range(32))
            assert w==k
            direct.append([degree,m,str(Q(k,den))])
    assert len(direct)==3 and sum(by)
    scalar=Q(3**(n+3),12**(n+2)*kin(rad))
    total=scalar*sum(by)
    print('oriented labelled words',(n+1)*factorial(n),'nonzero splits',sum(counts),
          'digits',len(str(total)),'seconds',round(perf_counter()-t,2),flush=True)
    return dict(momenta=ps,
                wave_components_by_leg=[[[list(ix),v] for ix,v in row.items()] for row in waves],
                doubled_weights=charges,routings=[left,right],exchange=rad,original_oriented_words=(n+1)*factorial(n),
                rational_arc_packets=2*len(sums),arc_applications_before_zeros=2*n*2**(n-1),
                identically_zero_at_site_arcs=[lz,rz],literal_arc_checks=[lc,rc],
                virtual_three_form_basis=165,nonzero_map_coefficients=nz,nonzero_subsets_by_first_arc_length=counts,
                literal_complete_index_sews=direct,raw_partial_sums_by_first_arc_length=list(map(str,by)),
                normalization=str(scalar),integrand=str(total),
                scope='One oriented labelled spinor FP cycle, external fluxes all on its two arcs and one free three-form exchange; all eleven FP-flux factors 1/12; no common graph weight or loop measure. Ordinary routed value on a distorted kinetic metric.')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');v=p.parse_args()
    publish('B19-lower-ghost.json',run(),v.verify)
