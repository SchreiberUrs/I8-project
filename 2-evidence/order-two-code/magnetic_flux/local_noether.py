"""Exact local-parameter Euler and current operations on the physical field chart."""
from local_spin_jets import Extension
from polarized_cochains import Probes
from higher_weil import pullback
from classical_superforms import *
from component_action import L
from natural_contractions import Atoms,apply_network
from collections import defaultdict

def first_body(W,h,C,psi,coordinate_flux=None,with_potential=True):
    if len(W.momenta)<4 or not (h or C or psi or coordinate_flux):return {}
    P=Probes(W,11,0);V=P.W
    flux=None if coordinate_flux is None else P.tensor(coordinate_flux)
    O=Classical(V,P.tensor(h),P.tensor(C),P.tensor(psi),flux)
    dx={a:unit(1<<a) for a in range(11)}
    t=total((a,V.mul(dx[mu],v)) for (mu,a),v in O.e.items())
    s=O.psi_value(t)
    potential=exterior(V,dx,O.C) if with_potential else {}
    cs=V.mul(potential,characteristic_value(V,O.R(t,s))) if potential else {}
    # K has at least four fields before its spinor coframes are pulled back.
    # Each such pullback costs one more field in the raw Taylor expansion.
    from higher_weil import engine
    keep=range(max(3,15-len(W.momenta)),12)
    val=add(cs,scale(engine(O).evaluate(t,s,keep),-1))
    return P.extract(val,1)

def first_density(W,h,C,psi):
    return first_body(W,h,C,psi)

def natural_density(network):
    return lambda W,h,C,psi:apply_network(Atoms(W,h,C,psi),network)

def natural_law(network):
    return lambda W,h,C,psi,eps:apply_network(Atoms(W,h,C,psi,eps),network)

def variation(W,h,C,psi,density,law):
    ext=Extension(W);V=ext.W
    H,P,S=ext.tensor(h),ext.tensor(C),ext.tensor(psi)
    eps=V.local_parameter(0)
    dh,dc,dp=law(V,H,P,S,eps)
    if not dh and not dc and not dp:return {}
    val=density(V,merge(H,dh),merge(P,dc),merge(S,dp))
    return ext.strip(val)

def parameter_euler(W,coefficients):
    e=[];cur=[]
    for (j,J),v in coefficients.items():
        tail=J
        while tail:
            a,tail=tail[-1],tail[:-1]
            cur.append(((a,j,tail),v))
            v=scale(W.d(a,v),-1)
        e.append((j,v))
    return total(e),total(cur)

def restore(W,e,cur):
    z=[((j,()),v) for j,v in e.items()]
    for (a,j,I),v in cur.items():
        z.append(((j,tuple(sorted(I+(a,)))),v))
        z.append(((j,I),W.d(a,v)))
    return total(z)

def ward(W,h,C,psi,pairs):
    raw=merge(*(variation(W,h,C,psi,Lk,Qj) for Lk,Qj in pairs))
    e,cur=parameter_euler(W,raw)
    if restore(W,e,cur)!=raw:raise ArithmeticError('parameter current identity')
    return e,cur
