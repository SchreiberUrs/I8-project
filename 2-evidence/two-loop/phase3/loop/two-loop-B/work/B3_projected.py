"""Projected-interaction variant: finite algebra checks for the classical bare BV defect.
All gamma words use the full quasi-Clifford relation. P is the + physical volume
projector on an ambient module with its opposite sector retained in the free action.
"""
from fractions import Fraction as Q
import B3_flux_sector as f

def sandwich(d):
    return {a:v for a,v in d.items() if sum(i>=11 for i in a)%2==0}

def projected_ff(I,J,n,sigma=1):
    # Relative to the unprojected Pauli contraction, insert a physical-volume
    # projector at the meeting of the two spinor vertices, on both external ends.
    used=set(I+J+(n,))
    ev={i for i in used if i>=11}
    dummy=max(used|{10})+1
    terms=[]
    for m,mult in [(i,1) for i in range(11)]+[(i,1) for i in ev]+[(dummy,-len(ev))]:
        for a,b in ((I,J),(J,I)):
            terms.append(f.scale(f.times(sandwich(f.bar_flux(m,a)),sandwich(f.pauli(m,n,b))),Q(mult,48)))
    return f.plus(*terms,f.scale(sandwich(f.stress(n,I,J)),Q(1,4)),sandwich(f.cs(I,J,n,sigma)))

def projected_cubic():
    # xi_+, psi_-(r=1), derivative along a unit direction in hat-minus-bar,
    # and F_2345=1. Use lower vector indices as in Michishita (2.1)-(2.6).
    I=(2,3,4,5)
    poly=f.plus(*[f.times(f.bar_flux(m,I),f.alt((m,11,1))) for m in range(11)])
    return f.scale(poly,Q(1,12))

def main():
    cubic=projected_cubic()
    assert cubic=={(1,2,3,4,5,11):Q(1,6)}
    for I,J,n in f.cases():
        for sigma in (-1,1):
            d=projected_ff(I,J,n,sigma)
            assert not f.physical(d,sigma)
    I=(1,2,3,11)
    J=(4,5,6,12)
    quartic=projected_ff(I,J,7)
    assert quartic=={(1,2,3,4,5,6,7,11,12):Q(1,6)}
    return dict(cubic_over_i=str(cubic),quartic_over_i=str(quartic))

if __name__=="__main__":
    print(main())
