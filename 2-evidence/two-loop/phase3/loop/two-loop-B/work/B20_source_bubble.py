"""Exact source-dependent one-loop bubble in the sharp CJS gravity/diffeomorphism sector."""
import argparse
from fractions import Fraction as F
from math import comb,factorial
from B20_pauli import half
from B20_projectors import record
import numpy as np


def contracted(k2,q2,s):
    # Incoming h momentum k, diffeo ghost q=p-k on the source, p^2=s.
    k2,q2,s=map(F,(k2,q2,s))
    x=(s+k2-q2)/2
    d=s-x
    w=s-x*x/k2             # w = (T_k p)^2
    kup=x-(x-k2)*d/(2*q2)
    kuw=-(x-k2)*w/(2*q2)
    puw=w-d*w/(2*q2)
    wuw=w-w*w/(2*q2)
    tr=10-w/(2*q2)
    xx=F(16,9)*w*w
    xy=F(16,9)*w
    yy=w*tr+F(7,9)*wuw
    return (xx*kup+xy*((s-2*x)*kuw+2*d*puw)+2*d*(s-2*x)*yy)/(k2*q2)


def literal(k,p):
    k=np.array(k,dtype=object);p=np.array(p,dtype=object)
    q=p-k;K=int(k@k);Q=int(q@q);s=int(p@p);x=int(k@p);d=s-x
    eye=np.eye(11,dtype=np.int64).astype(object)
    sym=lambda a,b:(np.outer(a,b)+np.outer(b,a))*F(1,2)
    T=eye-np.outer(k,k)*F(1,K);U=eye-np.outer(q,q)*F(1,2*Q)
    # Each vector labels the complete internal ghost at the given vertex.
    left=[k[i]*np.outer(p,p)+2*d*sym(eye[i],p) for i in range(11)]
    right=[-x*sym(q,e)+d*sym(p,e)+p[i]*sym(q,p) for i,e in enumerate(eye)]
    projected=[T@z@T for z in left]
    tl=[np.trace(T@z) for z in left];tr=[np.trace(T@z) for z in right]
    val=sum(U[i,j]*(2*np.sum(projected[i]*right[j])-F(2,9)*tl[i]*tr[j])
            for i in range(11) for j in range(11))/(K*Q)
    assert val==contracted(K,Q,s)
    return str(val)


def newton(q):
    # monomial coefficients of binomial(x-1,q)
    a=[F(1)]
    for j in range(1,q+1):
        b=[F(0)]*(len(a)+1)
        for i,v in enumerate(a):
            b[i]-=v;b[i+1]+=v/j
        a=b
    return a


def numerator():
    # With s=1, K^3 Q^2 clears the propagators. The result is a polynomial
    # of total degree <=6 by the homogeneous vertex and propagator degrees.
    val=lambda K,Q:contracted(K,Q,1)*K**3*Q**2
    z=[[val(i+1,j+1) for j in range(7)] for i in range(7)]
    out={}
    for a in range(7):
        for b in range(7):
            delta=sum((-1)**(a-i+b-j)*comb(a,i)*comb(b,j)*z[i][j]
                      for i in range(a+1) for j in range(b+1))
            if a+b>6:
                assert not delta
            for i,x in enumerate(newton(a)):
                for j,y in enumerate(newton(b)):
                    out[i,j]=out.get((i,j),F())+x*y*delta
    out={ij:v for ij,v in out.items() if v}
    for k,q in [(F(2,3),F(4,5)),(F(11,7),F(13,3)),(F(5,4),F(8,9))]:
        assert sum(v*k**i*q**j for (i,j),v in out.items())==val(k,q)
    return out


def bubble(a,b):
    if min(a,b)<=0:return F(0)
    # Coefficient divided by pi^(3/2) for d^11k/pi^(11/2) and p^2=1.
    return half(a+b-6)*half(5-a)*half(5-b)/(factorial(a-1)*factorial(b-1)*factorial(10-a-b))


def result():
    probes=[]
    for k,p in [([2,1,0,1], [1,3,-1,0]),([0,3,-2,1],[2,-1,-2,1]),([1,0,1,2],[2,1,-3,1])]:
        probes.append(literal(k+[0]*7,p+[0]*7))
    terms=numerator()
    active=[(3-i,2-j,x*bubble(3-i,2-j)) for (i,j),x in sorted(terms.items()) if i<3 and j<2]
    value=sum((v for _,__,v in active),F())
    assert value
    return dict(external_slots='metric antifield K_h=p tensor p, external diffeomorphism ghost c=p, p nonexceptional off shell',
        vertices='K_h times the nonlinear Lie derivative of h, and the canonical sharp-gauge shift of that vertex by the symmetrized derivative of the vector antighost',
        internal_lines='complete transverse sharp metric 2(Isym,T-T*T/9)/k^2 and vector ghost (I-qq/(2q^2))/q^2',
        normalization='Real Fourier symbols; strips the common action, Grassmann-order and Fourier-phase factor of the oriented graph. Loop measure d^11k/pi^(11/2).',
        uncontracted_index_controls=probes,numerator_monomials=len(terms),
        bubble_terms=[[a,b,str(v)] for a,b,v in active],
        common_finite_over_pi_to_three_halves=str(value),external_invariant_power='13/2',
        strict_minus_plane_at_epsilon_zero='0',
        scope='One graph of the full source-dependent G1 functional. All one-loop scalar ultraviolet Gamma arguments are half-integral in eleven dimensions; external p^2>0 permits infrared-safe continuation. Equality concerns the finite source form factor.')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');args=p.parse_args()
    z=result();record('B20-source-bubble',z,args.verify);print(z)

