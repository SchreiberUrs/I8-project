"""Exact finite-field coefficients in the single common toric shear parameter."""
from clebsch_jet_probe import np,inds,pairs,dual,sgn,plan_function,dense,upper_graphs,source_graphs,hc
from clebsch_upper_projection import Projection,pivots,pf,gz
from functools import cache
from math import comb
from time import monotonic
import sys
P=1009
W=np.array([-1,-1,1,1],np.int64)
def pars(it,modes,small):
    rng=np.random.default_rng(73753+167*it);K=[[],[]];C=[[],[]];powers=[[],[]]
    for s in range(2):
        for j in range(modes[s]):
            m=int(rng.integers(2));v=int(rng.integers(-3,4) if small else rng.integers(1,P));c=int(rng.choice([-2,-1,1,2]) if small else rng.integers(1,P))
            a=np.zeros(4,np.int64);a[s]=m-v;a[s+2]=v;K[s].append(a);C[s].append(c);powers[s].append(m)
    return K,C,powers
def raw(samples,R):
    n=len(samples);D=[np.zeros((R+1,n,len(inds(d)),6),np.int64) for d in range(7)]
    for z,(K,C,T) in enumerate(samples):
        for i,k in enumerate(K[0]):
            for j,l in enumerate(K[1]):
                a,b=T[0][i],T[1][j];c=C[0][i]*C[1][j];phi=(a*l-b*k)%P
                for r in range(min(R,a+b)+1):
                    first=comb(a+b,r);sec=comb(a+b-1,r-1) if r>0 else 0
                    X=np.array([(first*(k[x]*l[y]-k[y]*l[x])+sec*(W[x]*phi[y]-W[y]*phi[x]))%P for x,y in pairs])
                    Y=np.zeros(6,np.int64);Y[dual]=sgn*X*c%P
                    p=(k+l+r*W)%P;h={():1}
                    for d in range(7):
                        for J in inds(d):
                            if d:h[J]=h[J[:-1]]*p[J[-1]]%P
                        m=np.array([h[J] for J in inds(d)],np.int64)
                        D[d][r,z]+=(m[:,None]*Y)%P
    return [a%P for a in D]
class Ring:
    def __init__(self,D):
        self.n=D[0].shape[1];self.K=len(D[0]);self.tensor={};self.end={};self.components=[{} for _ in range(6)]
        for d,z in enumerate(D):
            if d<=5:
                t=np.zeros((self.K,self.n,4,4)+(4,)*d)
                for j,(a,b) in enumerate(pairs):
                    w=np.stack([dense(q[:,:,j],d) for q in z]);t[:,:,a,b]=w;t[:,:,b,a]=(-w)%P
                self.tensor[d]=t
            if d>=2:
                f=D[0][:,:,0,:];v=[]
                for r in range(self.K):
                    u=-sum(np.einsum('nsi,ni->ns',z[i],f[r-i][:,dual]*sgn) for i in range(r+1))%P
                    v.append(dense(u,d))
                self.end[d]=np.asarray(v,dtype=float)
                for j in range(6):self.components[j][d]=np.stack([dense(q[:,:,j],d) for q in z]).astype(float)
    def value(self,g,root):
        deg,rd,ops,_=plan_function()(tuple(g));v=[self.tensor[d] for d in deg]+[root[rd]]
        for i,j,pi,pj,n,m,k,rk in ops:
            x=v[i].transpose((0,)+tuple(j+1 for j in pi)).reshape(self.K,self.n,n,m)
            y=v[j].transpose((0,)+tuple(j+1 for j in pj)).reshape(self.K,self.n,m,k)
            out=np.asarray([sum(x[q]@y[r-q] for q in range(r+1))%P for r in range(self.K)])
            v.append(out.reshape((self.K,self.n)+(4,)*rk))
        return v[-1].reshape(self.K,self.n).astype(np.int64)
def evaluate(D):
    J=Ring(D);A=np.stack([J.value(g,J.end) for g in upper_graphs().reshape(-1,12)],axis=-1)
    S,w=source_graphs();l=np.stack([J.value(S[0][:4],q) for q in J.components],axis=-1);y=np.zeros_like(A[:,:,0])
    for wt,g in zip(w,S):
        if not wt:continue
        h=np.stack([J.value([i-3 for i in g[4:]],q) for q in J.components],axis=-1)
        for r in range(J.K):y[r]=(y[r]+wt*sum((l[i]*h[r-i][:,dual]*sgn).sum(axis=1) for i in range(r+1)))%P
    return A,y*pow(80,-1,P)%P
def run(n,R,save):
    A=[];Y=[];st=monotonic();pr=Projection(P);star=np.array([pf(v,P) for v in gz('local-data')['particular']],np.int64)
    for i in range(0,n,10):
        z,y=evaluate(raw([pars(j,(2,3),False) for j in range(i,min(i+10,n))],R));assert np.array_equal(z@star%P,y)
        A.append(z);Y.append(y)
        if (i+10)%80==0:print('sampled shear orders',i+10,R,round(monotonic()-st,1),flush=True)
    A=np.concatenate(A,axis=1);Y=np.concatenate(Y,axis=1)
    if save:np.savez_compressed(hc.HERE/('first-shear-orders-%d.npz'%R),binary=A.astype(np.uint16),source=Y.astype(np.uint16))
    for i in range(R+1):
        for z,y,tag in ((A[i],Y[i],'single'),(A[:i+1].reshape(-1,787),Y[:i+1].ravel(),'through')):
            b,u=pr.project(z);cols=pivots(np.column_stack((b,u,y)),P)[0]
            print(tag,i,'rows',len(z),'binary',len(pivots(z,P)[0]),'rank',len(cols),'source independent',430 in cols,flush=True)
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]),'--save' in sys.argv)

