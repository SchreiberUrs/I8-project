"""Tangent principal b2 and derivatives of the b0 and b1DD coefficients.

The five individually gauge-dependent omega-gamma-D terms are combined
in C0004's converted CK units before contraction. Every one of the 105
two-form entries is tested for exact tangency. Derivatives hold J fixed.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations,permutations
from math import prod,lcm
import numpy as np
from E0003_contact import AX,PAIRS,SIG
from E0004_barred import parity
from E0005_symbols import C,FIVE,G,RCOUNT,TRI,Frame,common_gcd,gmatrix,linearpoly,rgraft,skewpoly


def nonzero(m):
    return [(int(i),int(j),int(m[i,j])) for i,j in zip(*np.nonzero(m))]


@lru_cache(None)
def mat(indices):
    return gmatrix(indices)


def add_blade(out,ix,coef):
    if coef and len(set(ix))==len(ix):
        out[tuple(sorted(ix))]+=parity(ix)*coef


class JetFrame(Frame):
    def __init__(self):
        super().__init__()
        self.metric=[-v for v in SIG]
        self.F2=np.array(self.ml,dtype=np.int64)*(-np.asarray(SIG)[:,None])*np.asarray(SIG)
        # C0004's lower two-spinor even bilinear is -C.Gamma_ab.
        self.spl=[nonzero(m) for m in self.pd]
        self.smb=nonzero(self.mbd)
        self.nzM=[[i for i in AX if self.F2[a,i]] for a in AX]
        self.by3=defaultdict(list)
        self.by2=defaultdict(list)
        for key,value in self.five.items():
            if not value: continue
            for ix in permutations(key):
                coef=parity(ix)*value
                self.by3[ix[:3]].append((ix[3:],coef))
                self.by2[ix[:2]].append((ix[2:],coef))
        self.B2={}
        for s,t in combinations(range(15),2):
            ops=self.b2_matrices(s,t)
            assert not (ops@self.J.T).any(),(s,t,"non-tangent b2 slot")
            self.B2[s,t]=self.J@ops
        self.Bunit=common_gcd(self.B2.values())
        self.B2={st:v//self.Bunit for st,v in self.B2.items()}
        self.N1={}
        for s,K in enumerate(self.K):
            for k in AX:
                vec=np.zeros(32,dtype=np.int64)
                for tri,x in K.items():
                    if not x or k not in tri: continue
                    j=tri.index(k); uv=tri[:j]+tri[j+1:]
                    vec+=int(x)*(-1)**j*prod(SIG[a] for a in uv)*(mat(uv)@self.l)
                assert not (self.J@vec).any()
                self.N1[s,k]=vec
        self.Nunit=common_gcd(self.N1.values())
        self.N1={key:v//self.Nunit for key,v in self.N1.items()}
        self.deta=sum((4*int(self.mbd[a,b])*(self.l@C@mat((a,b))) for a,b in PAIRS if self.mbd[a,b]),
                      np.zeros(32,dtype=np.int64))
        assert int(self.deta@self.l)==2*self.eta
        self.dfive={ix:2*self.l@C@mat(ix) for ix in FIVE}
        self.dscale=lcm(self.eta*self.Aunit,self.eta*self.Vunit)
        self.dV=[(self.eta*g@self.spin_biv-np.outer(v*self.Vunit,self.deta))*
                 (self.dscale//(self.eta*self.Vunit)) for g,v in zip(G,self.v0)]
        # dA already restricted to its two downstream normal D's, never
        # differentiating the normal projector or the loop Gaussian.
        jtr={ix:prod(SIG[i] for i in ix)*self.J@mat(ix)@C@self.J.T for ix in TRI}
        self.dAn=[]
        for s,row in enumerate(self.three):
            data=np.zeros((9,9,32),dtype=np.int64)
            for (tri,five),val in row.items():
                if jtr[tri].any():
                    data+=int(val)*jtr[tri][:,:,None]*self.dfive[five][None,None,:]
            data=self.eta*data-2*self.Aunit*self.qdd[s][:,:,None]*self.deta
            self.dAn.append(data*(self.dscale//(self.eta*self.Aunit)))
        # Homogeneity of V/eta and A/eta^2 in lambda: degrees -1 and -2.
        assert all(np.array_equal(m@self.l,-self.dscale*v) for m,v in zip(self.dV,self.v0))
        assert all(np.array_equal(m@self.l,-2*self.dscale*a) for m,a in zip(self.dAn,self.qdd))

    @lru_cache(None)
    def b2_piece(self,a,b,c,d,e,f):
        # A sparse evaluation of C0004_ckb.T1 through T5. Scale CT by 126.
        g=self.metric
        out=defaultdict(int)
        L=int(self.F2[a,b]);M=int(self.F2[c,e])
        for ij,y in self.by3[c,d,e] if L else ():
            add_blade(out,(f,)+ij,21*L*y*prod(g[z] for z in ij))
        if d==f and L:
            for ijk,y in self.by2[c,e]:
                add_blade(out,ijk,6*L*g[d]*y*prod(g[z] for z in ijk))
            for i in self.nzM[c]:
                add_blade(out,(e,i),-27*L*g[d]*int(self.F2[c,i])*g[i])
        if M:
            for ijk,y in self.by2[f,a]:
                add_blade(out,(d,b)+ijk,7*M*y*prod(g[z] for z in ijk))
            if d==f:
                for i in self.nzM[a]:
                    add_blade(out,(b,i),63*M*g[d]*int(self.F2[a,i])*g[i])
        return [(ix,v) for ix,v in out.items() if v]

    def b2_matrices(self,s,t):
        parts=[self.smb,self.spl[s],self.spl[t]]
        out=defaultdict(int)
        for ix in permutations(range(3)):
            sign=parity(ix)
            for a,b,x in parts[ix[0]]:
                for c,d,y in parts[ix[1]]:
                    for e,f,z in parts[ix[2]]:
                        n=sign*x*y*z
                        for blade,v in self.b2_piece(a,b,c,d,e,f):
                            out[blade]+=n*v
        matrix=np.zeros((32,32),dtype=np.int64)
        for key,coef in out.items():
            if coef:
                spin_sign=1 if len(key)==5 else -1
                matrix+=spin_sign*coef*(mat(key)@C).T
        return matrix


if __name__=="__main__":
    import json
    f=JetFrame()
    print(json.dumps(dict(B2unit=f.Bunit,N1unit=f.Nunit,derivative_unit=f.dscale,
        nonzero_projected_B2=sum(bool(m.any()) for m in f.B2.values()),
        nonzero_N1=sum(bool(v.any()) for v in f.N1.values()),tangent_pairs=len(f.B2),
        euler_tests=len(f.dV)+len(f.dAn))))
