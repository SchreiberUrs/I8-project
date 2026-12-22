"""Exterior derivative of a classical relative cochain on actual component jets.

The observable accepts a Classical evaluator and frozen tangent coframe
polarizations. Tensor values are dictionaries of exterior-algebra scalars.
Free Lorentz spectator indices may afterwards be covariantly differentiated.
"""
from classical_superforms import *
from local_spin_jets import Extension,spin_variation

def omega_value(O,t):
    return total(((a,b),O.W.mul(t[c],v)) for (c,a,b),v in O.omega.items() if c in t)

def differential(O,t,s,read):
    W=O.W
    # c^mu=t^a e_a^mu and epsilon=s-c^mu psi_mu.
    c=total((mu,W.mul(t[a],v)) for (a,mu),v in O.inv.items() if a in t)
    eps=merge(s,{j:scale(v,-1) for j,v in O.psi_value(t).items()})
    observed=read(O,t,s)
    coeff=total((i,W.mul(z,W.d(mu,v))) for i,v in observed.items() for mu,z in c.items())
    if eps:
        def varied(ext,h,C,psi,flux=None):
            return read(Classical(ext.W,h,C,psi,flux),ext.tensor(t),ext.tensor(s))
        dspin=spin_variation(W,O.h,O.C,O.psi,varied,O.coordinate_flux)
        coeff=merge(coeff,total((i,W.mul(eps[j],v)) for i,ds in dspin.items() for j,v in ds.items() if j in eps))
    omega=omega_value(O,t)
    rotv=total((i,scale(W.mul(z,t[j]),-sg*ETA[i])) for (a,b),z in omega.items()
               for i,j,sg in ((a,b,1),(b,a,-1)) if j in t)
    rots=total((i,scale(W.mul(z,v),Q(-1,2))) for ab,z in omega.items() for i,v in act(W,ab,s).items())
    # The ordinary wave derivative above also differentiates the supplied
    # polarization values. Subtract their directional variation so this
    # computes the derivative of the coefficient functions, including when
    # an outer differential has substituted a field-dependent polarization.
    def probe_transport(values):
        return total((j,scale(W.mul(z,W.d(mu,v)),-1)) for j,v in values.items() for mu,z in c.items())
    dt=merge(O.vector_torsion(s),rotv,probe_transport(t))
    ds=merge(O.spin_torsion(t,s),rots,probe_transport(s))
    # Positive odd probe on the left supplies the signs of the entire Leibniz rule.
    ext=Extension(W);V=ext.W
    def shifted(a,d):
        return merge(ext.tensor(a),{i:V.mul(unit(1),ext.lift(v)) for i,v in d.items()})
    flux=None if O.coordinate_flux is None else ext.tensor(O.coordinate_flux)
    geom=Classical(V,ext.tensor(O.h),ext.tensor(O.C),ext.tensor(O.psi),flux)
    varied=read(geom,shifted(t,dt),shifted(s,ds))
    struct={i:part for i,v in varied.items() if (part:=ext.strip(v).get(None,{}))}
    return merge(coeff,struct)

def curvature_defect(O,t,s):
    W=O.W
    R=O.R(t,s);om=omega_value(O,t);parts=[]
    def ordered(d,i,j):
        if i==j:return {}
        return scale(d.get(tuple(sorted((i,j))),{}),1 if i<j else -1)
    for a,b in pairs:
        for j in range(11):
            x=W.mul(ordered(om,j,a),ordered(R,j,b));y=W.mul(ordered(om,j,b),ordered(R,a,j))
            if x or y:parts.append(((a,b),scale(add(x,y),-ETA[j])))
    return merge(differential(O,t,s,lambda o,E,S:o.R(E,S)),total(parts))
