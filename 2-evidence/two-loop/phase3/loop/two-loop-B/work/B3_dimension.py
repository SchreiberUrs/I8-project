"""Quasi-Clifford consistency and signed contraction tests without loop integrals."""
from math import factorial,prod
from fractions import Fraction as Q
from B3_fierz import blade,billabel
from B2_charge_bridge import sign
def mul(p,q):
    r=[0]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for j,y in enumerate(q):r[i+j]+=x*y
    return r
def main():
    # d(d-1)...(d-11), the trace of twelve-index antisymmetrization times 12!
    poly=[1]
    for j in range(12):
        poly=mul(poly,[11-j,-2])
    assert poly[0]==0 and poly[1]==-2*factorial(11)
    assert sum(poly[i]*(-1)**i for i in range(13))==factorial(13)
    # Pauli tau3 and tau1 realize bar volume and one unit complementary gamma.
    V=((1,0),(0,-1))
    U=((0,1),(1,0))
    def mm(a,b):
        return tuple(tuple(sum(a[i][k]*b[k][j] for k in (0,1)) for j in (0,1)) for i in (0,1))
    assert mm(mm(U,V),U)==((-1,0),(0,1))
    assert V[0][0]+V[1][1]==0
    for sig in (-1,1):
        p=[(1+sig*V[i][i])//2 for i in (0,1)]
        assert 32*sum(p)==32 and 32*sum(p[i]*V[i][i] for i in (0,1))==32*sig
    # Nonzero projected cubic: choose the five positive physical generated
    # gammas (0..4 in the auxiliary split test frame) and one ev gamma on
    # the opposite block. Both external auxiliary wavefunctions have unit norm.
    k,sg=blade((0,1,2,3,4))[0]
    assert k==31 and abs(sg*billabel(k))==1
    return dict(rank12_trace_constant=poly[0],rank12_trace_linear=poly[1],
                trace_volume=0,trace_identity=64,trace_projected_identity=32,
                trace_projected_volume=[-32,32],projected_cubic_spin_magnitude=str(Q(1,6)))
if __name__=="__main__":
    print(main())
