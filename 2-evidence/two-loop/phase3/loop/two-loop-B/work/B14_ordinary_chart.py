"""Common circle-chart Ward and cotangent checks in the differential exterior algebra."""
from fractions import Fraction as Q
from itertools import combinations
from math import prod


def exterior(a,b):
    out={}
    for i,x in a.items():
        for j,y in b.items():
            if i&j:continue
            n=sum((j&((1<<k)-1)).bit_count() for k in range(i.bit_length()) if i&(1<<k))
            k=i|j
            out[k]=out.get(k,0)+(-1)**n*x*y
    return {k:x for k,x in out.items() if x}


def add(*s):
    out={}
    for t,a in s:
        for k,x in a.items():out[k]=out.get(k,0)+t*x
    return {k:x for k,x in out.items() if x}


def wedge_demo():
    # Test a field-dependent parameter change in the two standard RR3 charts.
    V=lambda *ids:sum(1<<j for j in ids)
    B={V(1,3):2,V(2,4):-3}; A={V(0):1,V(3):-2}
    H={V(1,2,4):3,V(1,3,5):1}; F={V(0,1):2,V(4,5):-3}
    LA={0:3}; dLA={V(2):2,V(4):1}
    LB={V(4):3,V(6):2}; dLB={V(1,2):2,V(3,4):2}
    dg={V(2,5,6):1,V(0,1,4):2}
    dC={V(0,1,4,5):1,V(2,3,4,6):2}
    Cp=add((1,dC),(1,exterior(F,B)),(-1,exterior(A,H)))
    assert add((1,Cp),(-1,exterior(F,B)))==add((1,dC),(-1,exterior(A,H)))
    deltaC=add((1,dg),(1,exterior(LA,H)))
    direct=add((1,deltaC),(1,exterior(dLA,B)),(1,exterior(A,dLB)))
    dgp=add((1,dg),(1,exterior(dLA,B)),(1,exterior(LA,H)),(-1,exterior(F,LB)),(1,exterior(A,dLB)))
    assert direct==add((1,dgp),(1,exterior(F,LB))) and direct
    # A cotangent source for C' reads delta C' = delta C + delta A B + A delta B.
    source={k:(-1)**k.bit_count()*(k+1) for k in direct}
    pairing=lambda x:sum(source.get(k,0)*v for k,v in x.items())
    pullback=pairing(deltaC)+pairing(exterior(dLA,B))+pairing(exterior(A,dLB))
    assert pairing(direct)==pullback and pullback
    return {'gauge_and_cotangent_directional_read':pullback,'nonzero_transformed_components':len(direct)}


def charges():
    # Charge in twenty-fourths of the constant Einstein radion shift.
    trombone=-2
    internal_jacobian=18
    tangent_coframe=trombone
    normal_coframe=trombone+internal_jacobian
    epsilon=trombone//2
    psi_t,psi_y=epsilon,epsilon+internal_jacobian
    C3,B2=3*trombone,3*trombone+internal_jacobian
    KK1=-internal_jacobian
    assert (tangent_coframe,normal_coframe,epsilon,psi_t,psi_y)==(-2,16,-1,-1,17)
    assert (C3,B2,KK1)==(-6,12,-18)
    kinetic=9*trombone+internal_jacobian
    assert kinetic==0
    # At general background s phi ~ G_yy^-1 epsbar Gamma_y psi_y.
    assert -2*normal_coframe+epsilon+normal_coframe+psi_y==0
    assert epsilon+2*tangent_coframe+psi_t==C3
    assert epsilon+2*tangent_coframe+psi_y==B2
    assert epsilon+tangent_coframe+normal_coframe+psi_t==B2
    # Projected flux term in D_y epsilon and compact form gauge source.
    assert -psi_y+epsilon-3*tangent_coframe+B2==0
    assert -C3+KK1+B2==0
    ambient_weight=lambda w:(9-w)*trombone+internal_jacobian
    O,R=Q(ambient_weight(18),24),Q(ambient_weight(10),24)
    U=R+Q(2,3)
    sphere=-Q(5,2)
    assert (O,R,U)==(Q(3,2),Q(5,6),Q(3,2))
    assert U-sphere==4
    return {'twenty_fourth_charges':{'epsilon':epsilon,'coordinate_psi_mu':psi_t,'coordinate_psi_y':psi_y,
            'B2':B2,'RR1_and_internal_diffeomorphism':KK1,'RR3':C3,'tangent_coframe':tangent_coframe,
            'normal_coframe':normal_coframe},'s_phi_flux_and_RR_source_charge_checks':6,
            'restriction_O':str(O),'hard_KK':str(U),'classical_sphere':str(sphere)}


def certificate():
    return {'circle_charges':charges(),'two_RR_gauge_charts':wedge_demo()}


if __name__=='__main__':
    import json
    print(json.dumps(certificate(),indent=2))

