"""Evaluate classical torsion, generalized curvature and fluxes on physical jets.

Orthogonal mostly-plus component chart, oriented coordinate volume, ordinary
Grassmann coefficients. Vector coframe inputs t^a are odd and spinor inputs
s^alpha even in the evaluation algebra. Arbitrary independent polarized
choices recover the tensor coefficients. The returned curvature is LOWER ab.
"""
from component_laws import *
from metric_flux import curvature,sign
from functools import cached_property

def exterior(W,t,form):
    return add(*(W.product(*(t.get(a,{}) for a in axes(mask)),p) for mask,p in form.items()))

def wedge_spin(W,t,spin,power):
    return add(*(W.product(*(t[a] for a in ix),bil(W,spin,ix,spin,True))
                 for ix in combinations(sorted(t),power)))

def tangent_star(form):
    return {2047^m:scale(v,sign(m,2047^m)*prod(ETA[a] for a in axes(m))) for m,v in form.items()}

def klein(W,F,u,spin):
    """M_u(F) spin as in the actual local gravitino law."""
    terms=[]
    for m,f in F.items():
        ix=axes(m)
        if u in ix:
            p=ix.index(u);word=ix[:p]+ix[p+1:];c=Q(-(-1)**p,6)
        else:
            word=ix+(u,);c=Q(ETA[u],12)
        for j,v in act(W,word,spin).items():terms.append((j,scale(W.mul(f,v),c)))
    return total(terms)

class Classical:
    def __init__(self,W,h,C,psi,coordinate_flux=None):
        self.W,self.h,self.C,self.psi=W,h,C,psi
        self.coordinate_flux=coordinate_flux
        self.e,self.inv,self.omega,self.F=hatted(W,h,C,psi,coordinate_flux)
        self.p=by_leg(oneform_components(W,self.inv,psi))

    def psi_value(self,t):
        return total((j,self.W.mul(v,p)) for a,v in t.items() for j,p in self.p.get(a,{}).items())

    @cached_property
    def curl(self):
        W=self.W;coordinate=defaultdict(dict)
        for b,part in by_leg(self.psi).items():
            for (a,j),v in derivative(W,part,self.e,self.omega,self.F).items():
                if a==b:continue
                m=(1<<a)|(1<<b)
                coordinate[j][m]=add(coordinate[j].get(m,{}),scale(v,1 if a<b else -1))
        curls=defaultdict(dict)
        for j,terms in coordinate.items():
            for m,v in convert_form(W,self.inv,terms).items():curls[axes(m)][j]=v
        return dict(curls)

    def r(self,a,b):
        if a==b:return {}
        d=self.curl.get(tuple(sorted((a,b))),{})
        return d if a<b else {j:scale(v,-1) for j,v in d.items()}

    def vector_torsion(self,s):
        return {a:im(self.W,v,Q(-1,8)) for a in range(11) if (v:=bil(self.W,s,(a,),s))}

    def spin_torsion(self,t,s):
        pieces=[(j,self.W.product(t[a],t[b],v)) for (a,b),c in self.curl.items()
                if a in t and b in t for j,v in c.items()]
        for a,p in t.items():
            for j,v in klein(self.W,self.F,a,s).items():pieces.append((j,scale(self.W.mul(p,v),-1)))
        return total(pieces)

    def G4(self,t,s):
        return add(exterior(self.W,t,self.F),im(self.W,wedge_spin(self.W,t,s,2),Q(1,8)))

    def G7(self,t,s):
        return add(exterior(self.W,t,tangent_star(self.F)),im(self.W,wedge_spin(self.W,t,s,5),Q(-1,8)))

    def R02(self,s):
        W=self.W
        B=[]
        for m,f in self.F.items():
            I=axes(m)
            for a,b in pairs:
                v=scale(bil(W,s,(a,b)+I,s),ETA[a]*ETA[b])
                if a in I and b in I:
                    J=tuple(c for c in I if c not in (a,b))
                    v=add(v,scale(bil(W,s,J,s),2*sgn((a,b)+J)))
                if v:B.append(((a,b),im(W,W.mul(f,v),Q(1,48))))
        return total(B)

    def R11(self,t,s):
        W=self.W
        def form(a,b,u):
            return add(bil(W,s,(a,),self.r(b,u),True),scale(bil(W,s,(b,),self.r(a,u),True),-1),
                       scale(bil(W,s,(u,),self.r(a,b),True),-1))
        return total(((a,b),im(W,W.mul(v,k),Q(-1,8))) for a,b in pairs for u,v in t.items()
                     if (k:=form(a,b,u)))

    @cached_property
    def connection_curvature(self):
        W=self.W
        raw=total(((a,b,mu),scale(W.mul(v,y),ETA[a]*sg))
                  for (c,k,l),v in self.omega.items() for a,b,sg in ((k,l,1),(l,k,-1))
                  for (mu,j),y in self.e.items() if j==c)
        omega=defaultdict(dict)
        for (a,b,mu),v in raw.items():omega[a,b][1<<mu]=v
        R=curvature(W,omega)
        return {(a,b):{m:scale(v,ETA[a]) for m,v in convert_form(W,self.inv,f).items()}
                for (a,b),f in R.items() if a<b}

    def R(self,t,s):
        W=self.W;tp=self.psi_value(t)
        raw={i:exterior(W,t,f) for i,f in self.connection_curvature.items()}
        correction=merge(self.R11(t,tp),self.R02(tp))
        return merge(raw,self.R11(t,s),self.R02(s),{i:scale(v,-1) for i,v in correction.items()})

def characteristic_value(W,R):
    A={}
    for (a,b),v in R.items():
        A[a,b]=scale(v,ETA[a]);A[b,a]=scale(v,-ETA[b])
    from wave_jets import multiply_matrices
    A2=multiply_matrices(W,A,A)
    tr2=add(*(v for (a,b),v in A2.items() if a==b))
    return add(*(W.mul(v,A2.get((b,a),{})) for (a,b),v in A2.items()),scale(W.mul(tr2,tr2),Q(-1,4)))
