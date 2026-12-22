"""Generic ten-dimensional maximal cuts with independently varied loop/polarization projections."""
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys
import numpy as np

from pentabox_forest import LAYOUTS
from pentabox_maxcut import Sewing, inv


def affine(A,b,rng,p):
    M=np.column_stack((np.array(A,dtype=np.int64),b))%p
    cols=[]
    n=len(M[0])-1
    for j in range(n):
        row=len(cols)
        if row==len(M):
            break
        pivot=next((k for k in range(row,len(M)) if M[k,j]),None)
        if pivot is None:
            continue
        M[[row,pivot]]=M[[pivot,row]]
        M[row]=M[row]*inv(M[row,j],p)%p
        for i in range(len(M)):
            if i!=row:
                M[i]=(M[i]-M[i,j]*M[row])%p
        cols.append(j)
    assert len(cols)==len(M)
    result=np.array([rng.randrange(1,p) if i not in cols else 0 for i in range(n)])
    values=(M[:,-1]-M[:,:-1]@result)%p
    result[cols]=values
    assert np.array_equal(np.array(A)@result%p,np.array(b)%p)
    return result


class Generic(Sewing):
    def __init__(self,p,seed):
        super().__init__(p,seed)
        self.lam=np.array([[1,i] for i in self.rng.sample(range(2,90),5)])
        ctrl=np.array([[self.rng.randrange(1,32) for _ in range(3)] for j in range(2)])
        rest=[affine(self.lam[3:].T,-self.lam[:3].T@row,self.rng,p) for row in ctrl]
        self.tilde=np.column_stack([np.concatenate((a,b)) for a,b in zip(ctrl,rest)])
        self.k=[self.vect(np.outer(l,r)%p) for l,r in zip(self.lam,self.tilde)]
        self.s=np.array(self.k)@np.array(self.k).T%p
        assert not any(sum(self.k)%p) and all(self.s[i,j] for i,j in combinations(range(5),2))
        self.u,self.v=self.pair(4)

    def pair(self,j):
        return ((self.unit[j]+self.i*self.unit[j+1])%self.p,
                (self.unit[j]-self.i*self.unit[j+1])*inv(2,self.p)%self.p)

    def null_pair(self,l,r,opposite=0):
        p=self.p
        a,A=self.pair(6)
        b,B=self.pair(8)
        l=(l+self.rng.randrange(1,p)*self.u+self.rng.randrange(1,p)*self.v)%p
        r=(r+self.rng.randrange(1,p)*self.u+self.rng.randrange(1,p)*self.v)%p
        X=-(l@l)*inv(2,p)%p
        Y=-(r@r)*inv(2,p)%p
        Z=(opposite-l@r)%p
        L=(l+a+X*A+Z*B)%p
        R=(r+b+Y*B)%p
        assert (L@L)%p==(R@R)%p==0 and L@R%p==opposite%p
        return L,R

    def maxcut(self,t):
        p=self.p
        ext=np.vstack((np.eye(4,dtype=np.int64),-np.ones(4,dtype=np.int64)))
        A,b=[],[]
        for path,(x,y) in zip(LAYOUTS[t],((1,0),(0,1),(-1,-1))):
            v=np.zeros(4,dtype=np.int64)
            for leg in path:
                v+=ext[leg]
                A.append(np.concatenate((x*v,y*v)))
                b.append(v@self.s[:4,:4]@v*inv(2,p)%p)
        dots=affine(A,b,self.rng,p).reshape(2,4)
        tang=[affine(np.array(self.k)[:4,:4],q,self.rng,p) for q in dots]
        L,R=self.null_pair(*(np.concatenate((v,np.zeros(6,dtype=np.int64))) for v in tang))
        mom=[]
        for path,start in zip(LAYOUTS[t],(L,R,(-L-R)%p)):
            segment=[start]
            for leg in path:
                segment.append((segment[-1]-self.k[leg])%p)
            assert all(q@q%p==0 and q.any() for q in segment)
            mom.append(segment)
        return mom

    def expected(self,t,mom,plus):
        if len(plus) not in (2,3):
            return 0
        if len(plus)==2:
            pair=plus
            wave=self.v
        else:
            pair=[i for i in range(5) if i not in plus]
            wave=self.u
        l,r=[path[0] for path in mom[:2]]
        c=self.s[3,4]*(l@wave%self.p) if t<2 else self.s[2,3]*(l@wave%self.p)+self.s[0,1]*(r@wave%self.p)
        return int(c)%self.p*pow(int(self.s[pair[0],pair[1]]),2,self.p)%self.p

def main():
    results=[]
    stats=dict(polarizations=0,ward=0,reference=0)
    for p in (1009,65537):
        for seed in (51,63):
            w=Generic(p,seed)
            for t in range(3):
                mom=w.maxcut(t)
                ref=w.reference(mom)
                for mask in range(32):
                    plus=[i for i in range(5) if mask>>i&1]
                    e=[w.u if i in plus else w.v for i in range(5)]
                    pieces=w.sew(t,mom,e,ref)
                    absolute=w.expected(t,mom,plus)
                    orientation=1 if t==0 else -1
                    assert sum(pieces)%p==orientation*128*absolute%p,(p,seed,t,mask,pieces,absolute)
                    # Boson and three Majorana-Weyl cycles are separately gauge invariant on the cut.
                    if mask in (3,19):
                        alternate=w.sew(t,mom,e,w.reference(mom))
                        assert alternate==pieces
                        stats['reference']+=1
                    if mask==3:
                        for leg in range(5):
                            waves=list(e)
                            waves[leg]=w.k[leg]
                            ward=w.sew(t,mom,waves,ref)
                            assert all(x==0 for x in ward),ward
                            stats['ward']+=1
                    stats['polarizations']+=1
                    results.append([p,seed,t,mask,pieces,absolute])
    print(stats)
    if '--save' in sys.argv:
        root=Path(__file__).resolve().parent
        out=dict(inputs={name:sha256((root/name).read_bytes()).hexdigest() for name in ('pentabox_tendim.py','pentabox_maxcut.py','pentabox_vector.py')},
                 stats=stats,orientation_times_factor=[128,-128,-128],tests=results)
        (root/'pentabox-tendim.json').write_text(json.dumps(out,separators=(',',':'))+'\n')

if __name__=='__main__':
    main()

