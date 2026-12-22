"""Check the local contact coefficients in an exact noncommuting vector-field model.
An independent evaluation then identifies their nonzero common projection on C's fixture.
"""
from fractions import Fraction
from itertools import permutations
import json
from E0003_sewn import flint
from E0003_sources import record as source_record


def parity(a):
    return (-1)**sum(i>j for k,i in enumerate(a) for j in a[k+1:])


def record():
    ring=flint.fmpq_mpoly_ctx.get(("x","y","z"))
    x,y,z=ring.gens()
    X=lambda f:f.derivative(0)
    Y=lambda f:f.derivative(1)+x*f.derivative(2)
    S=lambda f:2*f.derivative(2)/3
    P=lambda f,g:X(f)*Y(g)-Y(f)*X(g)
    B=lambda f,g:P(f,g)+(f*S(g)-g*S(f))/2
    cyclic=((0,1,2),(1,2,0),(2,0,1))
    checks=[]
    for args in [(x,y,z), (x*y+z, y*y-x, x*z+1),
                 (x*z+y**3,z*y+x**2,x+y+z**2), (1+x**3,y*z-x,z**3+x)]:
        inner=lambda op:sum(op(op(args[i],args[j]),args[k]) for i,j,k in cyclic)
        full,only_P=inner(B),inner(P)
        wedge=sum(P(args[i],args[j])*S(args[k]) for i,j,k in cyclic)
        # Odd u; Q=d/du, T=uS on u-independent inputs. Extract the three
        # independent odd source markers from the monomial -(T Psi) P(Psi,Psi).
        # All six orders are included. Q on u gives the coefficient below.
        quartic=sum(parity(q)*S(args[q[0]])*P(args[q[1]],args[q[2]])
                    for q in permutations(range(3)))
        assert wedge and 2*only_P==-3*wedge and 2*(full-only_P)==-wedge
        assert full+quartic==0 and quartic==2*wedge
        checks.append(dict(jacobi_P=str(only_P),source=str(full-only_P),
                           Q_quartic=str(quartic),total=str(full+quartic)))
    # C's N-normalized R2*dR1 has ratio -3 to {q,T_unit}. The canonical
    # relation R M R=3 S/2 therefore converts S_canonical to -2 S_unit.
    # E0003_engine.py verifies this ratio independently of the quartic.
    units=source_record()
    w=Fraction(units["source_quartic_marked_factor"])
    assert w
    W=-2*w
    pieces=[-3*W/2,-W/2,2*W]
    assert all(pieces) and sum(pieces)==0
    return dict(symbolic_polynomial_checks=checks,
                physical_projection=dict(raw_unit_w=str(w),canonical_wedge_in_raw_w_units="-2",
                                         exchange_P_over_w=str(pieces[0]/w),
                                         binary_source_over_w=str(pieces[1]/w),
                                         Q_quartic_over_w=str(pieces[2]/w),total_over_w="0",
                                         deliberately_omitted_source_over_w=str((pieces[0]+pieces[2])/w)))


if __name__=="__main__":
    print(json.dumps(record(),indent=2))
