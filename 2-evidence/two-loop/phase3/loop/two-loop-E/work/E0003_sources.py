"""Actual marked form gauge state, neighboring flux, and a physical gravitino.
Tests a nonzero component of the r^0 descent and of the r^3 quartic/source.
"""
from fractions import Fraction as F
from itertools import combinations, permutations
from math import gcd, lcm, prod
from random import Random
import json
from E0003_contact import (AX,BASIS,FX,PAIRS,PAIR_SIGNS,SIG,add,blade,contacts,coordinates,
                           dot,fixture,ga,kernel,lower,mv,pairing,rref,scalar,scale,unit)


def integral_row(v):
    den=lcm(*(F(x).denominator for x in v))
    raw=[int(x*den) for x in v]
    div=gcd(*raw)
    if not div:
        return raw
    return [k//div for k in raw]


def determinant(m):
    a=[list(map(F,row)) for row in m]
    ans=F(1)
    for i in range(len(a)):
        j=next((j for j in range(i,len(a)) if a[j][i]),None)
        if j is None:
            return F(0)
        if i!=j:
            a[i],a[j]=a[j],a[i]
            ans=-ans
        v=a[i][i]
        ans*=v
        for j in range(i+1,len(a)):
            c=a[j][i]/v
            a[j]=[u-c*w for u,w in zip(a[j],a[i])]
    return ans


def slash(low,spin):
    pieces=[scale(ga(i,spin),low[i]) for i in AX if low[i]]
    return [sum(xs) for xs in zip(*pieces)]


def spin_state(O,lowk):
    # Null transverse vector e and a Dirac spinor in ker(k/) intersect ker(e/).
    native=FX["vector"]({3:1,8:1})
    elow=integral_row(mv(O,lower(native)))
    klow=integral_row(lowk)
    assert dot(elow,elow)==dot(elow,klow)==dot(klow,klow)==0
    for i in range(32):
        spin=integral_row(slash(klow,slash(elow,unit(i))))
        if any(spin):
            break
    assert any(spin) and not any(slash(klow,spin)) and not any(slash(elow,spin))
    assert len(rref([elow,klow],11)[1])==2
    return elow,spin,i


def s3_vector(lam,bar,n,eta):
    tangent=kernel([[pairing(bar,ga(a,x)) for x in BASIS] for a in AX],32)
    assert len(tangent)==23
    for ids in combinations(range(23),3):
        h,j,k=[tangent[i] for i in ids]
        form=2*(pairing(bar,h)*pairing(j,k)-pairing(bar,j)*pairing(h,k)+pairing(bar,k)*pairing(h,j))
        if form:
            break
    else:
        raise AssertionError("T three-form is zero on this frame")
    ct=lambda v:[PAIR_SIGNS[31-i]*v[31-i] for i in range(32)]
    vec=[0]*32
    for a,b in PAIRS:
        if n[a][b]:
            # Lower the two Lorentz indices on LU(ab)^T lambda. Transposing
            # both G matrices contributes the same metric signs, canceling them.
            w=ct(ga(b,ga(a,ct(lam))))
            vec=add(vec,scale(w,2*n[a][b]))
    vec=scale(vec,F(8*form,eta**3))
    assert any(vec) and all(pairing(lam,ga(a,vec))==0 for a in AX)
    return vec,ids,form


def u4(lam,slots,elow,spin):
    # Implements C0003_superfields.printed_U4 (2305.19898 (4.31)) with
    # psi_b = e_b u. Factorizing its vector slot keeps all operations exact.
    y=[[pairing(lam,ga(a,s)) for a in AX] for s in slots]
    z=[[[-pairing(lam,blade((a,b),s)) for b in AX] for a in AX] for s in slots]
    p1=[[pairing(s,ga(a,spin)) for a in AX] for s in slots]
    p2=[[[-pairing(s,blade((a,b),spin)) for b in AX] for a in AX] for s in slots]
    ye=[scalar(row,elow) for row in y]
    result=0
    for ix in permutations(range(4)):
        i,j,k,l=ix
        term1=ye[j]*sum(SIG[a]*y[i][a]*z[k][a][c]*SIG[c]*p1[l][c] for a in AX for c in AX)
        term2=ye[k]*sum(SIG[a]*y[i][a]*SIG[b]*y[j][b]*p2[l][a][b] for a in AX for b in AX)
        sign=(-1)**sum(a>b for i0,a in enumerate(ix) for b in ix[i0+1:])
        result+=sign*(term1-term2)
    return F(result,5)


def record(tilted=False):
    O,p,k=fixture()
    lam,bar,n,eta,pi=coordinates(2,tilted)
    S,ids,form=s3_vector(lam,bar,n,eta)
    elow,spin,spin_seed=spin_state(O,k[0])
    # Decomposable s=(2,10), actual neighboring polarization C1=(4,8,9).
    # Both are transported as covariant external indices in the same O.
    cols=list(zip(*O))
    gauge_indices=(2,10)
    c1=FX["POLS"][1]
    pol=[cols[i] for i in gauge_indices+c1]
    assert all(dot(v,p[0])==0 for v in pol[:2]) and all(dot(v,p[1])==0 for v in pol[2:])
    y=[[pairing(lam,ga(a,x)) for x in BASIS] for a in AX]
    lines=[[sum(c[a]*y[a][i] for a in AX) for i in range(32)] for c in pol]
    _,pivots=rref(lines,32)
    assert len(pivots)==5 and not any(mv(lines,S))
    vol=determinant([[row[j] for j in pivots] for row in lines])
    ker=[integral_row(v) for v in kernel(lines,32)]
    rng=Random(210)
    for attempt in range(1,6):
        slots=[]
        for j in range(3):
            coeff=[rng.randint(-2,2) for _ in ker]
            slots.append([sum(v[i]*a for v,a in zip(ker,coeff)) for i in range(32)])
        four=u4(lam,[S]+slots,elow,spin)
        if four:
            break
    assert four and vol
    # Lambda_s=(1/4)Y^a Y^b s_ab and U_C=-(1/8)Y^a Y^b Y^c C_abc.
    # On the 5 pivot and 4 null slots their wedge with U_psi factorizes.
    state=F(-3,8)*vol*four
    parts=contacts(p,k,pi)
    vals=[v*state for v in parts]
    # At theta^8 and r^3, S acts by an odd derivative on U_psi. Its
    # contractions into Lambda_s and U_C1 vanish by tangency of S.
    # Listed value is the stripped ordered Q(T psi) x R0 Lambda x R0 U_C.
    qt=scalar(p[0],mv(pi,p[1]))*state
    assert all(vals) and sum(vals)==0 and qt
    # Independent physical Ward checks: F(d s)=0 and p0 ^ p1 ^ (p0+p1)=0.
    def minor3(v,w,x,ix):
        return determinant([[r[a] for a in ix] for r in (v,w,x)])
    assert all(minor3(p[0],p[1],add(p[0],p[1]),ix)==0 for ix in combinations(AX,3))
    return dict(gauge_plane=list(gauge_indices),flux_plane=list(c1),gauge_parameter="C0003 Lambda_s",
                psi="e_b u, k/ u=e/ u=0, e.k=0, e independent of k",spin_seed=spin_seed,
                pure_normal_t=2,eta=str(eta),r_slots=list(ids),r_three_form=str(form),
                theta_pivot_indices=pivots,theta_kernel_seed=210,theta_draws=attempt,
                s3_nonzero_spin_components={str(i):str(v) for i,v in enumerate(S) if v},
                common_theta_witness=str(state),source_quartic_marked_factor=str(qt),
                ordered_exchange_witness=list(map(str,vals)),signed_exchange_sum=str(sum(vals)),
                source_quartic_nonzero=bool(qt),scope="local tensors on three physical/source wave slots; full common contact operator is sewn by its identity")


if __name__=="__main__":
    print(json.dumps({"normal_line":record(),"compact_rotation":record(True)},indent=2))
