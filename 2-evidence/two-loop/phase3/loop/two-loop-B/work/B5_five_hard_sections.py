"""Alternating S5 section data in the two-soft five-hard Sym^3 label sector."""
from B4_seven_label_bound import *
from itertools import combinations
import numpy as np
from B5_soft_clifford_modules import rr,P
import random
class Family:
    def __init__(self,n):
        self.n=n;self.two=list(combinations(range(n),2));self.three=list(combinations(range(n),3))
        self.perms=list(permutations(range(n)));self.sg=np.array([parity(p) for p in self.perms],np.int64)
        def permute(sets):
            return np.array([[sets.index(tuple(sorted(p[i] for i in t))) for p in self.perms] for t in sets]),np.array([[parity(tuple(p[i] for i in t)) for p in self.perms] for t in sets],np.int64)
        self.i2,self.s2=permute(self.two);self.i3,self.s3=permute(self.three)
    def tabs(self,frames):
        z=np.array(frames,np.int64);a,b,r=z[:,0],z[:,1],z[:,2]
        mass=lambda i,j:(a[:,i]*b[:,j]-a[:,j]*b[:,i])%P
        v=np.array([mass(i,j) for i,j in self.two])
        h=np.array([(mass(i,j)*r[:,k]+mass(j,k)*r[:,i]+mass(k,i)*r[:,j])%P for i,j,k in self.three])
        return v[self.i2]*self.s2[:,:,None],h[self.i3]*self.s3[:,:,None]
    def value(self,tabs,word):
        x,y=tabs;m,h=word;z=self.sg[:,None]
        for j in m:z=z*x[j]%P
        for j in h:z=z*y[j]%P
        return z.sum(axis=0)%P
def frames(n,num,seed):
    gen=np.random.default_rng(seed);z=gen.integers(0,P,(num,3,n));z[:,:,-1]=-z[:,:,:-1].sum(axis=2);return z%P
@cache
def words():
    f=Family(5);rng=random.Random(12090);t=f.tabs(frames(5,26,299));cols=[];ws=[]
    while len(cols)<10:
        w=(tuple(sorted(rng.choices(range(10),k=5))),tuple(sorted(rng.choices(range(10),k=3))))
        v=f.value(t,w)
        if len(rr(np.array(cols+[v]).T,P)[1])>len(cols):ws.append(w);cols.append(v)
    return ws
def stencil():
    V=np.array([[pow(t,j,P) for j in range(17)] for t in range(17)],np.int64)
    return rr(np.column_stack((V,np.eye(17,dtype=np.int64))),P)[0][:,17:]
def soft_rows(sim=False):
    f=Family(5);ws=words();st=stencil();rows=[];details=[]
    for s in ((2,) if sim else (1,)):
        h=5-s;z=frames(h,10,1118);rng=np.random.default_rng(81790)
        for j,base in enumerate(z):
            f0=np.zeros((3,5),np.int64);f0[:,:h]=base
            delta=np.zeros_like(f0);delta[:2,h:]=rng.integers(0,P,(2,s));delta[:2,h-1]=-delta[:2,h:].sum(axis=1)
            for softpower in range(4):
                # The term with k soft auxiliary factors is recovered by exact
                # cubic polarization. For two soft legs all three r are on the first.
                rd=np.zeros_like(f0);rd[2,h]=1;rd[2,h-1]=-1
                if sim:
                    f0[2]=rd[2];tabs=f.tabs([(f0+t*delta)%P for t in range(17)])
                    vals=np.column_stack([f.value(tabs,w) for w in ws])
                    for a in [3]:details.append(('two',j,a));rows.append(st[a]@vals%P)
                    break
                V=np.array([[pow(a,i,P) for i in range(4)] for a in range(4)],np.int64)
                co=rr(np.column_stack((V,np.eye(4,dtype=np.int64))),P)[0][softpower,4:]
                vals=0
                for a in range(4):
                    tabs=f.tabs([(f0+t*delta+a*rd)%P for t in range(17)])
                    vals=vals+int(co[a])*np.column_stack([f.value(tabs,w) for w in ws])%P
                for n in range(3-softpower):
                    details.append((j,softpower,n));rows.append(st[n]@vals%P)
    return np.array(rows,np.int64),details
def hardmerge():
    f=Family(5);ws=words();rows=frames(6,24,3292);z=np.zeros((len(rows),10),np.int64)
    for i,j in combinations(range(6),2):
        rest=[h for h in range(6) if h not in (i,j)]
        fused=np.concatenate(((rows[:,:,i]+rows[:,:,j])[:,:,None],rows[:,:,rest]),axis=2)%P
        tabs=f.tabs(fused);br=(rows[:,0,i]*rows[:,1,j]-rows[:,0,j]*rows[:,1,i])%P
        for k,w in enumerate(ws):z[:,k]+=(-1)**(i+j)*br*f.value(tabs,w)%P
    return z%P
def print_rank(name,Z):
    _,cs,rs=rr(Z,P)
    from B5_soft_tate_weights import nmod_mat
    print(name,len(cs),'minor',int(nmod_mat(Z[np.ix_(rs,cs)].tolist(),P).det()),flush=True)
def main():
    f=Family(5);ws=words();t=f.tabs(frames(5,26,299));print_rank('basis',np.column_stack([f.value(t,w) for w in ws]))
    a,_=soft_rows();b,_=soft_rows(True);print_rank('regularity',a);print_rank('plus two soft',np.vstack((a,b)));print_rank('hard-only merger',hardmerge())
if __name__=='__main__':main()
