"""Exact de Donder graviton propagator on the four normal metric waves of the rank-eight lower read."""
from fractions import Fraction
from hashlib import sha256
from itertools import combinations_with_replacement
from math import lcm
from time import perf_counter
import json
import physical_gravitino_cut
import numpy as np
from flint import fmpq_mat
from A0021_fixture import eta,waves,dot
from A0021_pauli_volume import subs
from A0013_angular_transfer import controls

IDX=list(combinations_with_replacement(range(11),2))
U,V=np.array(IDX).T
B=np.zeros((66,11,11),np.int64)
for n,(a,b) in enumerate(IDX):B[n,a,b]=B[n,b,a]=1
Z=np.zeros((11,11),np.int64)
eins=np.einsum
def leven(k,A):
    return eins('b,...dc->...dbc',k,A)+eins('c,...db->...dbc',k,A)-eins('d,...bc->...dbc',k,A)
def derivative(k,G):
    return 2*(eins('c,...cab->...ab',k,G)-eins('b,...cac->...ab',k,G))
def gamma2(A,B):
    return eins('...ccd,...dab->...ab',A,B)-eins('...cbd,...dac->...ab',A,B)
def tr(x):return np.trace(x,axis1=-2,axis2=-1)
def sym(A):return A+A.swapaxes(-1,-2)
def rat(A):return fmpq_mat(A.tolist())
def subset_mom(p):return [sum((v for i,v in enumerate(p) if s>>i&1),np.zeros(11,np.int64)) for s in range(16)]

class Einstein:
    def __init__(self,hs,ps):
        h=[eta@v@eta for v in hs];p=[eta@v for v in ps];self.h=h;self.p=p
        P=self.P=subset_mom(p)
        I=self.I=[eta.copy()];vol=[Fraction(1)];L=self.L=[leven(k,a) for k,a in zip(p,h)]
        G=self.G=[np.zeros((11,11,11),np.int64)];Ric=[Z.copy()]
        for s in range(1,16):
            ix=[i for i in range(4) if s>>i&1];i0=ix[0];a=s^(1<<i0)
            I.append(-sum(eta@h[i]@I[s^(1<<i)] for i in ix))
            vol.append(sum(vol[t]*int(tr(I[a^t]@h[i0])) for t in subs(a))/2)
            G.append(sum(eins('cd,dab->cab',I[s^(1<<i)],L[i]) for i in ix))
            Ric.append(derivative(P[s],G[s])+sum(gamma2(G[t],G[s^t]) for t in subs(s)))
            assert np.array_equal(Ric[s],Ric[s].T)
        self.scale=lcm(*(x.denominator for x in vol));self.V=[int(x*self.scale) for x in vol]
        J=self.J=[sum(I[t]@Ric[s^t] for t in subs(s)) for s in range(16)]
        self.Ric=Ric
        A=self.A=[sum(2*J[t]@I[s^t]-tr(J[t])*I[s^t] for t in subs(s)) for s in range(16)]
        self.density=[sum(self.V[t]*A[s^t] for t in subs(s)) for s in range(16)]
    def response(self,k,available):
        I,V,G,J,A=self.I,self.V,self.G,self.J,self.A
        dI={};dV={};dG={};dJ={};dA={};dR={};N={}
        for s in sorted(subs(available)):
            parts=list(subs(s))
            dI[s]=-sum(I[t]@B@I[s^t] for t in parts)
            dV[s]=sum(V[t]*tr(I[s^t]@B) for t in parts)
            dG[s]=eins('cd,vdab->vcab',I[s],leven(k,B))
            for i in range(4):
                if s>>i&1:dG[s]+=eins('vcd,dab->vcab',dI[s^(1<<i)],self.L[i])
            dR[s]=derivative(k+self.P[s],dG[s])+sum(gamma2(dG[t],G[s^t])+gamma2(G[t],dG[s^t]) for t in parts)
            dJ[s]=sum(dI[t]@self.Ric[s^t]+I[t]@dR[s^t] for t in parts)
            dA[s]=sum(2*(dJ[t]@I[s^t]+J[t]@dI[s^t])-tr(dJ[t])[:,None,None]*I[s^t]-tr(J[t])*dI[s^t] for t in parts)
            N[s]=sum(2*V[t]*dA[s^t]+dV[t][:,None,None]*A[s^t] for t in parts)
            assert np.array_equal(N[s],N[s].swapaxes(-1,-2))
        return N
    def green(self,k,ward):
        P=self.P;size=66;N={};m=[k+p for p in P]
        mass=[int(x@eta@x) for x in m];assert all(mass)
        for j in range(16):
            for s,o in self.response(m[j],15^j).items():N[j,s]=o
        # Check the gauge-fixed flat symbol on every symmetric input.
        up=eta@B@eta;v=eta@k;div=2*(up@k)-tr(eta@B)[:,None]*v
        gf=sym(eins('a,vb->vab',v,div))-eins('ab,v->vab',eta,div@k)
        want=-(2*up-tr(eta@B)[:,None,None]*eta)*mass[0]
        assert np.array_equal(N[0,0]-4*self.scale*gf,4*self.scale*want)
        ward_ok=0
        if ward:
            # Tensor-density naturality under xi exp(k.x), including Lie differentiation of the background.
            for s in range(16):
                for v in np.eye(11,dtype=np.int64):
                    a=sym(np.outer(k,eta@v))
                    lhs=eins('v,vij->ij',a[U,V],N[0,s])
                    for i in range(4):
                        if not s>>i&1:continue
                        b=(self.p[i]@v)*self.h[i]+sym(np.outer(k,self.h[i]@v))
                        lhs+=eins('v,vij->ij',b[U,V],N[1<<i,s^(1<<i)])
                    d=self.density[s];rhs=2*((v@m[s])*d-sym(np.outer(v,k@d)))
                    assert np.array_equal(lhs,rhs),(s,v,lhs-rhs)
                    ward_ok+=1
        Gs=[rat(np.eye(size,dtype=np.int64))];edges={};flags=0
        for s in range(1,16):
            z=fmpq_mat(size,size)
            for b in subs(s):
                if not b:continue
                j=s^b;X=N[j,b];K=9*(eta@X@eta)-tr(eta@X)[:,None,None]*eta
                if not np.any(K):continue
                e=rat(K[:,U,V].T)/(72*self.scale*mass[s])
                edges[j,b]=e;z+=e*Gs[j]
            Gs.append(z)
        if ward:
            seed=rat(np.eye(size,dtype=np.int64)[:,[12,40]]);tot=fmpq_mat(size,2)
            def walk(s,y):
                nonlocal flags,tot
                if s==15:tot+=y;flags+=1;return
                for b in subs(15^s):
                    if (s,b) in edges:walk(s|b,edges[s,b]*y)
            walk(0,seed);assert tot==Gs[-1]*seed
        return Gs,mass,edges,ward_ok,flags
def main():
    controls();s0=perf_counter();fixture,p,hs,_=waves(rank=8)
    q=np.array([2,-1,1,3,2,3,1,-2,1,1,3],np.int64);x=Einstein(hs[:4],p[:4]);k=eta@q
    V0,m,edges,checks,orders=x.green(k,True);first=perf_counter()-s0
    Vr,mr,_,_,_=x.green(-k-x.P[-1],False)
    pi=rat(np.array([[9*(eta[i,k]*eta[j,l]+eta[i,l]*eta[j,k])-2*eta[i,j]*eta[k,l] for k,l in IDX] for i,j in IDX],np.int64))/18
    assert V0[15]*pi/m[0]==(Vr[15]*pi/mr[0]).transpose()
    dig=sha256();blocks=[]
    for j,z in enumerate(V0):
        a=[(i,str(v)) for i,v in enumerate(z.entries()) if v];dig.update(str(a).encode());blocks.append([j,len(a)])
    print(json.dumps(dict(rank=8,proper_inverse_masses=m,nonzero_by_subset=blocks,open_transitions=len(edges),
        full_ordered_flags=orders,Liedensity_Ward_entire_symmetric_tensors=checks,nonzero_entries=sum(v for j,v in blocks),
        free_gauge_symbol_inputs=132,reverse_full_propagator_components=66**2,coefficient_digest=dig.hexdigest(),
        first_direction_seconds=first,seconds=perf_counter()-s0,
        units='Einstein-Hilbert Hessian of the lower-index metric, linear flat de Donder gauge, normalized positive Dyson factor 2 Pi delta(sqrt(g) G)/D. All background derivatives and determinant factors included.'),indent=2))
if __name__=='__main__':main()

