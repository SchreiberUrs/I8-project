"""Physical ten-dimensional SYM multiplet on all eight propagators of a five-gluon cubic graph."""
from functools import reduce
from hashlib import sha256
from itertools import combinations, permutations
import json
from pathlib import Path
from random import Random
import sys
import numpy as np

from pentabox_forest import LAYOUTS


def inv(x,p):
    return pow(int(x)%p,-1,p)

def det(a,b):
    return int(a[0]*b[1]-a[1]*b[0])

def linear3(A,b,p):
    M=np.column_stack((A,b))%p
    for j in range(3):
        i=next(i for i in range(j,3) if M[i,j])
        M[[j,i]]=M[[i,j]]
        M[j]=M[j]*inv(M[j,j],p)%p
        for i in range(3):
            if i!=j:
                M[i]=(M[i]-M[i,j]*M[j])%p
    return M[:,-1]

class Sewing:
    def __init__(self,p,seed):
        self.p=p
        self.unit=np.eye(10,dtype=np.int64)
        self.i=next(x for x in range(2,p) if x*x%p==p-1)
        I=np.eye(2,dtype=np.int64)
        X=np.array([[0,1],[1,0]],dtype=np.int64)
        Y=np.array([[0,-self.i],[self.i,0]],dtype=np.int64)%p
        Z=np.diag([1,-1])
        self.gamma=np.array([reduce(lambda a,b:np.kron(a,b)%p,[Z]*k+[S]+[I]*(4-k)) for k in range(5) for S in (X,Y)])
        self.rng=Random(seed)
        self.lam=np.array([[1,j] for j in self.rng.sample(range(1,40),5)])
        A=np.array([[x*x,x*y,y*y] for x,y in self.lam]).T
        given=np.array(self.rng.sample(range(1,16),2))
        factors=np.concatenate((given,linear3(A[:,2:],-A[:,:2]@given,p)))
        assert all(factors)
        self.tilde=self.lam*factors[:,None]%p
        self.k=[self.vect(np.outer(a,b)) for a,b in zip(self.lam,self.tilde)]
        assert not any(sum(self.k)%p)
        self.u=(self.unit[2]+self.i*self.unit[4])%p
        self.v=(self.unit[2]-self.i*self.unit[4])*inv(2,p)%p
        self.s=np.array(self.k)@np.array(self.k).T%p
        assert all(self.s[i,j] for i,j in combinations(range(5),2))

    def vect(self,P):
        a,b,c,d=map(int,P.ravel())
        return (self.unit[0]*(a+d)+self.unit[1]*(a-d)*inv(self.i,self.p)
                +self.unit[2]*(b-c)+self.unit[3]*(b+c)*inv(self.i,self.p))*inv(2,self.p)%self.p

    def slash(self,k):
        return np.tensordot(k%self.p,self.gamma,axes=1)%self.p

    def choose_cut(self,t,branch,transpose):
        p=self.p
        l,r=self.lam,self.tilde
        if t<2:
            ellM=np.outer(l[0],(r[0]+det(l[1],l[2])*inv(det(l[0],l[2]),p)*r[1])%p)%p
            ell=self.vect(ellM)
            if branch==0:
                R=self.vect(np.outer(l[4],ellM[0]))
            else:
                R=self.vect(np.outer(l[0],r[4]))
            num=self.s[3,4] if t==0 else -(ell@self.k[3])
            rr=R*(int(num)*inv(R@self.k[3],p)%p)%p
        else:
            e=det(l[0],l[1])*inv(det(l[4],l[1]),p)%p
            f=det(l[2],l[3])*inv(det(l[4],l[3]),p)%p
            ell=self.vect(np.outer(l[4],r[0]))*e%p
            rr=self.vect(np.outer(l[4],r[2]))*f%p
        if transpose:
            ell[2]=-ell[2]%p
            rr[2]=-rr[2]%p
        mom=[]
        for path,start in zip(LAYOUTS[t],(ell,rr,(-ell-rr)%p)):
            q=[start]
            for j in path:
                q.append((q[-1]-self.k[j])%p)
            assert all(np.any(v) and v@v%p==0 for v in q)
            mom.append(q)
        assert not any(sum(path[-1] for path in mom)%p)
        return mom

    def cubic(self,a,b,c):
        d=self.unit
        return (d[:,:,None]*(a-b)[None,None,:]+d[None,:,:]*(b-c)[:,None,None]+d[:,None,:]*(c-a)[None,:,None])%self.p

    def reference(self,mom):
        p=self.p
        while True:
            h=self.vect(np.outer([1,self.rng.randrange(1,p)],[1,self.rng.randrange(1,p)]))
            if all(h@q%p for path in mom for q in path):
                return h

    def projector(self,h,q):
        return (self.unit-(np.outer(h,q)+np.outer(q,h))*inv(h@q,self.p))%self.p

    def sew(self,t,mom,e,ref):
        p=self.p
        bos=[]
        forward=[]
        backward=[]
        for path,q in zip(LAYOUTS[t],mom):
            B=self.projector(ref,q[0])
            F=self.slash(q[0])
            G=self.slash(-q[-1])
            for j,leg in enumerate(path):
                V=np.tensordot(self.cubic(-q[j],self.k[leg],q[j+1]),e[leg],axes=(1,0))%p
                B=(B@V%p)@self.projector(ref,q[j+1])%p
                F=(F@self.slash(e[leg])%p)@self.slash(q[j+1])%p
            for j in reversed(range(len(path))):
                G=(G@self.slash(e[path[j]])%p)@self.slash(-q[j])%p
            bos.append(B)
            forward.append(F)
            backward.append(G)
        left=self.cubic(*(q[0] for q in mom))
        right=self.cubic(*(-q[-1] for q in mom))
        for i in range(3):
            right=np.moveaxis(np.tensordot(bos[i],right,axes=(1,i))%p,0,i)
        vector=int(np.sum(left*right)%p)
        loops=[]
        for h in range(3):
            i,j=[x for x in range(3) if x!=h]
            # Tr(F_i gamma_right G_j gamma_left), summed over the unpaired vector path.
            A=forward[i]@self.gamma%p
            B=backward[j]@self.gamma%p
            T=np.einsum('nab,mba->mn',A,B)%p
            relative=(-1)**len(LAYOUTS[t][j])
            loops.append(relative*int(np.sum(bos[h]*T)%p)*inv(2,p)%p)
        return [vector]+loops

    def expect(self,t,mom,plus):
        if len(plus)!=2:
            return 0
        l,r=[x[0] for x in mom[:2]]
        c=self.s[3,4]*(l@self.v%self.p) if t<2 else self.s[2,3]*(l@self.v%self.p)+self.s[0,1]*(r@self.v%self.p)
        if t==1:
            c=-c
        return int(c)%self.p*pow(int(self.s[plus[0],plus[1]]),2,self.p)%self.p

def main():
    ratios={}
    n=0
    results=[]
    for p in (1009,65537):
        for seed in (71,72):
            w=Sewing(p,seed)
            for t in range(3):
                for branch in range(2 if t<2 else 1):
                    for trans in (False,True):
                        mom=w.choose_cut(t,branch,trans)
                        ref=w.reference(mom)
                        for plus in ((),(0,),(0,1),(0,2),(1,3),(2,4),(3,4)):
                            e=[w.u if j in plus else w.v for j in range(5)]
                            pieces=w.sew(t,mom,e,ref)
                            total=sum(pieces)%p
                            expected=w.expect(t,mom,plus)
                            key=(p,t)
                            if expected:
                                factor=total*inv(expected,p)%p
                                if '--debug' not in sys.argv:
                                    assert factor==ratios.setdefault(key,factor) and factor,(key,seed,branch,trans,plus,pieces,expected,factor,ratios)
                                else:
                                    print(t,branch,trans,plus,pieces,expected,factor)
                            elif '--debug' not in sys.argv:
                                assert total==0,(key,seed,branch,trans,plus,pieces)
                            else:
                                print(t,branch,trans,plus,pieces,expected)
                            n+=1
                            results.append([p,seed,t,branch,int(trans),plus,pieces,expected])
        if '--debug' in sys.argv:
            break
    if '--save' in sys.argv:
        root=Path(__file__).resolve().parent
        record=dict(script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),ratios={str(k):v for k,v in ratios.items()},count=n,tests=results)
        (root/'pentabox-maxcut.json').write_text(json.dumps(record,separators=(',',':'))+'\n')
    print('physical sums',n,'ratios',ratios)

if __name__=='__main__':
    main()

