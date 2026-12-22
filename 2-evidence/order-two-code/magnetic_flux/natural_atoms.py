"""Bosonically natural jet generators in the LC component chart.

All vector ports are covariant tangent indices. A spinor index, when present,
is the final index and is upper. Use all ordered covariant derivatives.
Redundancies of the raw spanning set are harmless in the exact image section.
"""
from classical_superforms import *
from functools import cache,cached_property
from metric_flux import d

class Atoms:
    def __init__(self,W,h,C,psi,epsilon=None,coordinate_flux=None):
        self.W,self.h,self.C,self.psi=W,h,C,psi
        self.e,self.iv,self.det=frame_data(W,h)
        self.epsilon=epsilon or {}
        self.coordinate_flux=coordinate_flux
        self.read=cache(self.read)
    @cached_property
    def omega(self):
        return lc(self.W,self.e,self.iv)
    @cached_property
    def omega_mixed(self):
        v=defaultdict(list)
        for (a,b,c),coef in self.omega.items():
            v[b].append((a,c,scale(coef,-ETA[b])))
            v[c].append((a,b,scale(coef,ETA[c])))
        return v
    def fundamental(self,species):
        W=self.W
        if species=='eps':return {(j,):z for j,z in self.epsilon.items()}
        if species=='psi':return oneform_components(W,self.iv,self.psi)
        if species=='F':
            f=convert_form(W,self.iv,d(W,self.C) if self.coordinate_flux is None else self.coordinate_flux)
            return {I:scale(p,sgn(I)) for m,p in f.items() for I in permutations(axes(m))}
        if species!='R':raise ValueError(species)
        geom=Classical(W,self.h,{},{});cur={}
        for (a,b),value in geom.connection_curvature.items():
            for m,p in value.items():
                i,j=axes(m)
                for k,l,x in ((a,b,1),(b,a,-1)):
                    for u,v,y in ((i,j,1),(j,i,-1)):cur[u,v,k,l]=scale(p,x*y)
        return cur
    def read(self,species,n):
        if not n:return self.fundamental(species)
        prev=self.read(species,n-1);W=self.W;spin=ranks[species][1]
        terms=[]
        for I,v in prev.items():
            for (a,mu),iv in self.iv.items():
                z=W.mul(iv,W.d(mu,v))
                if z:terms.append(((a,)+I,z))
            axes0=I[:-1] if spin else I
            for pos,b in enumerate(axes0):
                for a,c,omega in self.omega_mixed.get(b,()):
                    z=W.mul(omega,v)
                    if z:terms.append(((a,)+I[:pos]+(c,)+I[pos+1:],z))
            if spin:
                for (a,b,c),omega in self.omega.items():
                    j,z,ph=matrix((b,c))[I[-1]]
                    v1=scale(W.mul(omega,phase(W,v,ph)),Q(z,2))
                    if v1:terms.append(((a,)+I[:-1]+(j,),v1))
        return total(terms)

ranks={'F':(4,False),'R':(4,False),'psi':(1,True),'eps':(0,True),
       'intr_f':(4,False),'intr_r':(2,True),'intr_k':(4,False),'trans':(1,False),'ghost_spin':(0,True),'eps2':(0,True),'eq_frame':(2,False),'eq_C':(3,False),'eq_psi':(1,True),
       'out_vector':(1,False),'out_lorentz':(2,False),'out_theta':(2,False),'out_spin':(0,True),
       'out_frame':(2,False),'out_C':(3,False),'out_psi':(1,True)}
weights={'F':2,'R':4,'psi':1,'eps':-1}
