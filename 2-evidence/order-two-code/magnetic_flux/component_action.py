"""Physical D=11 component action, including all four-gravitino terms.

All input waves are off shell. An undifferentiated action density is returned
in unscaled plane jets. Suppress the global 1/(2 kappa^2), take sigma=+1.
The connection and curvature use ordered exterior components.
"""
from component_laws import *
from metric_flux import curvature,wedge
def scalar_curvature(W,e,inv,o):
    # Convert the lowered tangent connection to a mixed endomorphism one-form.
    raw=total(((a,b,mu),scale(W.mul(v,y),ETA[a]*sg))
              for (c,k,l),v in o.items() for a,b,sg in ((k,l,1),(l,k,-1))
              for (mu,j),y in e.items() if j==c)
    omega=defaultdict(dict)
    for (a,b,mu),v in raw.items():omega[a,b][1<<mu]=v
    R=curvature(W,omega);parts=[]
    for (a,b),form in R.items():
        if a==b:continue
        read=add(*(scale(W.product(inv.get((a,j),{}),inv.get((b,k),{}),v),1)
                   for mask,v in form.items() for j,k in [axes(mask)]),
                 *(scale(W.product(inv.get((a,k),{}),inv.get((b,j),{}),v),-1)
                   for mask,v in form.items() for j,k in [axes(mask)]))
        parts.append(scale(read,ETA[b]))
    return add(*parts)
def rs_contraction(W,psi,e,inv,spin,F):
    p=by_leg(psi);terms=[]
    for lam,part in p.items():
        dv=by_leg(oneform_components(W,inv,derivative(W,part,e,spin,F)))
        for (c,l),il in inv.items():
            if l!=lam:continue
            for b,v in dv.items():
                for a in range(11):
                    if len({a,b,c})!=3:continue
                    for k,y in act(W,(a,b,c),v).items():terms.append(((a,k),W.mul(il,y)))
    return total(terms)
def action(W,h,C,psi,coordinate_flux=None):
    e,inv,oh,Fh=hatted(W,h,C,psi,coordinate_flux);_,_,det=frame_data(W,h)
    ct=d(W,C) if coordinate_flux is None else coordinate_flux
    F=convert_form(W,inv,ct);p=by_leg(oneform_components(W,inv,psi))
    support=tuple(p);plus={}
    if len(support)>=2:
        for a,b in pairs:
            for c in range(11):
                if c==a or c==b:continue
                t=add(*(bil(W,p[j],(a,b,c,j,k),p[k]) for j in support for k in support if j!=k))
                if t:plus[c,a,b]=im(W,t,Q(ETA[a]*ETA[b]*ETA[c],16))
    spin=merge(oh,plus);avg=merge(oh,{k:scale(v,Q(1,2)) for k,v in plus.items()})
    grav=scalar_curvature(W,e,inv,spin)
    D=by_leg(rs_contraction(W,psi,e,inv,avg,{}))
    kinetic=im(W,add(*(bil(W,v,(),D[a]) for a,v in p.items() if a in D)),Q(-1,2))
    flux=add(*(scale(W.mul(v,v),Q(-prod(ETA[a] for a in axes(m)),2)) for m,v in F.items()))
    pauli=[]
    Fc=merge(F,Fh)
    for m,v in Fc.items():
        ix=axes(m)
        first=add(*(bil(W,p[a],(a,)+ix+(b,),p[b]) for a in support for b in support if a!=b))
        second=add(*(scale(bil(W,p[a],(b,c),p[z]),sgn((a,b,c,z))*ETA[a]*ETA[z])
                     for a,b,c,z in permutations(ix) if a in support and z in support))
        pauli.append(W.mul(v,add(scale(first,24),scale(second,12))))
    P=im(W,add(*pauli),Q(-1,384))
    CS=scale(wedge(W,C,wedge(W,ct,ct)).get(2047,{}),Q(1,6))
    return {name:v for name,v in (('R',W.mul(det,grav)),('RS',W.mul(det,kinetic)),
            ('F2',W.mul(det,flux)),('Pauli',W.mul(det,P)),('CFF',CS)) if v}
def L(W,h,C,psi):return add(*action(W,h,C,psi).values())
