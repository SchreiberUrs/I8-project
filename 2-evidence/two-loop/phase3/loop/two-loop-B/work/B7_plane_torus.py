"""Integral one-leg plane characters and exact torus evaluation of GL8 and Spin7 coefficients."""
from B7_intrinsic_char import *
from B7_global_dimensions import isprime,pw
import numpy as np
from collections import Counter
@cache
def signs(n):return [(p,(-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:])) for p in permutations(range(n))]
class T:
    def __init__(self,L,p):
        self.L=L;self.p=p;self.nodes=np.array(list(combinations(range(1,(L+1)//2),3)),np.int64)
        root=next(v for i in range(2,p) if (v:=pow(i,(p-1)//L,p))!=1)
        self.tab=np.array([pow(root,j,p) for j in range(L)],np.int64)
        self.spin=self.tab[(self.nodes@np.array(list(product((-1,1),repeat=3))).T)%L]
        self.hseq=[np.ones(len(self.nodes),np.int64)]
        self.es=[self.hseq[0]]+[np.zeros(len(self.nodes),np.int64) for _ in range(8)]
        for v in self.spin.T:
            for j in range(8,0,-1):self.es[j]=(self.es[j]+v*self.es[j-1])%p
        den=self.alternant((5,3,1),1)
        self.measure=(-den*den%p)*pow(pow(L,3,p),-1,p)%p
        assert int(self.measure.sum()%p)==1
    @cache
    def alternant(self,q,ell):
        t=self.tab
        out=0
        for pi,sg in signs(3):
            a=1
            for i in range(3):
                v=self.nodes[:,i]*ell*q[pi[i]]
                a=a*(t[v%self.L]-t[(-v)%self.L])%self.p
            out=out+sg*a
        return out%self.p
    @cache
    def b(self,weight,ell):
        v=tuple(a+b for a,b in zip(weight,(5,3,1)))
        return self.alternant(v,ell)*pw(self.alternant((5,3,1),ell),self.p-2,self.p)%self.p
    @cache
    def sy(self,k,ell):
        return sum(self.b((2*j,0,0),ell) for j in range(k,-1,-2))%self.p
    @cache
    def sympair(self,a,b,ell):
        return sum(self.sy(a-i,ell)*self.sy(b-i,ell)%self.p for i in range(min(a,b)+1))%self.p
    @cache
    def actual(self,k,w,t,ell):
        rho=(9,7,5,3,1);aa=3+w-k;out=0
        for lam in species(t):
            u=tuple(x+y for x,y in zip(lam,rho))
            for i,j in permutations(range(5),2):
                tail=tuple(l for l in range(5) if l not in (i,j));seq=(i,j)+tail
                ps=(-1)**sum(x>y for a,x in enumerate(seq) for y in seq[a+1:])
                for a,b in product((-1,1),repeat=2):
                    x=a*u[i]-rho[0]-t+2*w;y=b*u[j]-rho[1]-t+2*w+2*aa
                    if min(x,y)<0 or x%2 or y%2:continue
                    v=tuple(u[l]-h for l,h in zip(tail,(5,3,1)))
                    out+=ps*a*b*(self.sympair(x//2,y//2,ell)*self.b(v,ell)%self.p)
        return out%self.p
    @cache
    def fock(self,j,ell):
        if j not in range(9):return 0
        z=self.spin
        if ell==1:return self.es[j]
        ans=0
        for ids in combinations(range(8),j):
            t=1
            for h in ids:t=t*z[:,h]%self.p
            ans=ans+pw(t,ell,self.p) if ids else ans+1
        return ans%self.p
    @cache
    def fibre(self,k,w,t,status,j,part):
        if status=='K':return self.sy(part,j)
        v=self.actual(k,w,t,j)
        if status=='I':return v
        a=2*k-2*w-2;t0=sum(self.sy(h,j)*self.fock(t+a-2*h,j)%self.p for h in range(w+1))
        return (t0-v)%self.p
    def symspin(self,k):
        if k<0:return 0
        while len(self.hseq)<=k:
            d=len(self.hseq)
            self.hseq.append(sum((-1)**(j-1)*(self.es[j]*self.hseq[d-j]%self.p) for j in range(1,min(8,d)+1))%self.p)
        return self.hseq[k]
    @cache
    def gl8(self,wt):
        l=tuple(q-wt[-1] for q in wt if q>wt[-1]);d=len(l)
        if not d:return 1
        ls=len(self.nodes);M=np.empty((ls,d,d),np.int64)
        for i in range(d):
            for j in range(d):M[:,i,j]=self.symspin(l[i]-i+j)
        out=np.ones(ls,np.int64);ids=np.arange(ls)
        for i in range(d):
            k=i+np.argmax(M[:,i:,i]!=0,axis=1);u=M[:,i].copy();M[:,i]=M[ids,k];M[ids,k]=u
            pivot=M[:,i,i];out=out*np.where(k==i,pivot,-pivot)%self.p
            if i+1<d:
                v=M[:,i+1:,i]*pw(pivot,self.p-2,self.p)[:,None]%self.p
                M[:,i+1:,i+1:]=(M[:,i+1:,i+1:]-v[:,:,None]*M[:,None,i,i+1:])%self.p
        return out
    @cache
    def comp(self,cs):
        if not cs:return 1
        return self.comp(cs[:-1])*self.fibre(*cs[-1])%self.p
    @cache
    def scalar(self,wt,cs):
        return int(((self.measure*self.gl8(wt)%self.p)*self.comp(cs)%self.p).sum()%self.p)
def gl_dim(wt):
    return int(prod(F(wt[i]-wt[j]+j-i,j-i) for i in range(len(wt)) for j in range(i+1,len(wt))))
if __name__=='__main__':
    x=T(31,311);assert not np.any((x.gl8((1,0,0,0,0,0,0,0))-x.b((1,1,1),1))%x.p)
    for k,w in ((2,0),(3,0),(4,1),(5,2),(6,3)):
        for t in range(2*w+3):
            d=2*w+2-t;assert physical(k,w,d)<=padded(k,w,d)
    print('Spin7 and GL8 exterior and dimension checks passed')
