"""Color-ordered gluon/fermion tree currents, ten-dimensional triple-cut state sums and KLT."""
from functools import cache
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from pathlib import Path
import sys
import numpy as np

from pentabox_forest import LAYOUTS
from pentabox_tendim import Generic,inv


def batchdot(a,b):
    return np.sum(a*b,axis=-1,keepdims=True)


class Currents:
    def __init__(self,w,k,e,open_ids):
        self.w=w
        self.p=w.p
        self.k=k
        self.gamma=w.gamma
        n=10**len(open_ids)
        self.e={}
        for i in k:
            if i in open_ids:
                digit=open_ids.index(i)
                self.e[i]=w.unit[(np.arange(n)//10**digit)%10]
            elif i in e:
                self.e[i]=np.broadcast_to(e[i],(n,10))
        self.n=n
        self.cache={}

    def current(self,I,off=True):
        key=(I,off)
        if key in self.cache:
            return self.cache[key]
        if len(I)==1:
            return self.e[I[0]]
        p=self.p
        K=sum(self.k[i] for i in I)%p
        result=np.zeros((self.n,10),dtype=np.int64)
        for j in range(1,len(I)):
            a,b=self.current(I[:j]),self.current(I[j:])
            P=sum(self.k[i] for i in I[:j])%p
            Q=(K-P)%p
            result+=((batchdot(a,b)%p)*(P-Q)+batchdot(a,(Q+K)%p)%p*b-batchdot(b,(K+P)%p)%p*a)%p
            for k in range(j+1,len(I)):
                u,v=self.current(I[j:k]),self.current(I[k:])
                result+=(2*(batchdot(a,v)%p)*u-(batchdot(a,u)%p)*v-(batchdot(u,v)%p)*a)%p
        result%=p
        if off:
            result=result*inv(K@K,p)%p
        self.cache[key]=result
        return result

    def gluons(self,order):
        return batchdot(self.current(order[:-1],False),self.e[order[-1]]).ravel()%self.p

    def fermions(self,order,i,j):
        """Dirac matrix on the oriented external fermion line i->j; all momenta outgoing."""
        p=self.p
        at=order.index(i)
        o=order[at:]+order[:at]
        end=o.index(j)
        left,right=o[1:end],o[end+1:]
        @cache
        def grow(a,b):
            if a==len(left) and b==0:
                return np.broadcast_to(np.eye(32,dtype=np.int64),(self.n,32,32))
            out=np.zeros((self.n,32,32),dtype=np.int64)
            for side in (0,1):
                for n in range(1,(len(left)-a if side==0 else b)+1):
                    u,v=(a+n,b) if side==0 else (a,b-n)
                    block=left[a:u] if side==0 else right[v:b]
                    g=np.tensordot(self.current(block),self.gamma,axes=(1,0))%p
                    if u!=len(left) or v:
                        subset=(i,)+left[:u]+right[v:]
                        q=(-sum(self.k[t] for t in subset))%p
                        prop=self.w.slash(q)*inv(q@q,p)%p
                        g=(g@prop%p)@grow(u,v)%p
                    out+=g if side==0 else -g
            return out%p
        return grow(0,len(right))


def compact_cut(w,subset):
    p=w.p
    K=sum(w.k[i] for i in subset)%p
    x=np.zeros(10,dtype=np.int64)
    y=x.copy()
    for z in (x,y):
        z[:4]=[w.rng.randrange(1,p) for _ in range(4)]
    cross=(-(K@K)*inv(2,p)-K@(x+y))%p
    a,b=w.null_pair(x,y,cross)
    c=(-K-a-b)%p
    assert c@c%p==0
    return [a,b,c]


def bases(ids,k,p):
    root=ids[0]
    mids=list(permutations(ids[1:-2]))
    orders1=[(root,)+alpha+ids[-2:] for alpha in mids]
    orders2=[(root,)+beta+ids[-2:][::-1] for beta in mids]
    K=np.zeros((len(mids),len(mids)),dtype=np.int64)
    for i,a in enumerate(mids):
        for j,b in enumerate(mids):
            val=1
            for h,z in enumerate(a):
                q=(k[root]+sum((k[t] for t in a[:h] if b.index(t)<b.index(z)),start=np.zeros(10,dtype=np.int64)))%p
                val=val*int(2*(k[z]@q)%p)%p
            K[i,j]=val
    return orders1,orders2,K


def tree_tensors(w,ids,k,e,reverse,orders):
    allg=Currents(w,k,e,(5,6,7))
    one=[Currents(w,k,e,(h,)) for h in (5,6,7)]
    data=[]
    for order in orders:
        # Array's reshaped indices are the reverse of the enumerated base-ten digits.
        g=allg.gluons(order).reshape(10,10,10).transpose(2,1,0)
        mats=[]
        for h,curr in zip((5,6,7),one):
            i,j=[a for a in (5,6,7) if a!=h]
            if reverse:
                i,j=j,i
            mats.append(curr.fermions(order,i,j))
        data.append((g,mats))
    return data


def project(t,pr,p):
    for i in range(3):
        t=np.moveaxis(np.tensordot(pr[i],t,axes=(1,i))%p,0,i)
    return t


def partial_pairs(w,L,R,cut,ref):
    p=w.p
    pr=[w.projector(ref,q) for q in cut]
    M=np.zeros((len(L),len(R)),dtype=np.int64)
    q=[w.slash(v) for v in cut]
    for j,(gR,FR) in enumerate(R):
        g=project(gR,pr,p)
        dual=[]
        for h in range(3):
            i,jj=[n for n in range(3) if n!=h]
            f=(q[jj]@FR[h]%p)@q[i]%p
            dual.append(np.tensordot(pr[h],f,axes=1)%p)
        for i,(gL,FL) in enumerate(L):
            z=int(np.sum(gL*g)%p)
            for h in range(3):
                z+=int(np.sum(FL[h]*dual[h].transpose(0,2,1))%p)*inv(2,p)
            M[i,j]=z%p
    return M


def physical(w,subset,cut,e,ref):
    p=w.p
    other=[i for i in range(5) if i not in subset]
    sides=[]
    for side,labels in enumerate((list(subset),other)):
        ids=tuple(labels+[5,6,7])
        k={j:w.k[j] for j in labels}
        k.update({j+5:((-1)**side*v)%p for j,v in enumerate(cut)})
        b1,b2,K=bases(ids,k,p)
        data=tree_tensors(w,ids,k,e,bool(side),b1+b2)
        sides.append((data[:len(b1)],data[len(b1):],K))
    L,L2,KL=sides[0]
    R,R2,KR=sides[1]
    A=partial_pairs(w,L,R,cut,ref)
    B=partial_pairs(w,L2,R2,cut,ref)
    n=int(np.sum(A*((KL@B%p)@KR.T%p))%p)
    return n,A,B


def routed(w,subset,cut,plus):
    p=w.p
    counts=[0]*3
    parts=[0]*3
    pairs=list(subset)
    for order in permutations(range(5)):
        for t,layout in enumerate(LAYOUTS):
            paths=[tuple(order[i] for i in path) for path in layout]
            for js in product(*(range(len(path)+1) for path in paths)):
                left={k for path,j in zip(paths,js) for k in path[:j]}
                if left==set(subset):
                    orientation=1
                elif left==set(range(5))-set(subset):
                    orientation=-1
                else:
                    continue
                for perm in permutations(range(3)):
                    starts=[]
                    den=1
                    for path,j,k in zip(paths,js,perm):
                        mom=(orientation*cut[k]+sum((w.k[h] for h in path[:j]),start=np.zeros(10,dtype=np.int64)))%p
                        starts.append(mom)
                        for idx in range(len(path)+1):
                            if idx!=j:
                                den=den*int(mom@mom%p)%p
                            if idx<len(path):
                                mom=(mom-w.k[path[idx]])%p
                    assert not any(sum(starts)%p)
                    l,r=starts[:2]
                    if len(plus)==2:
                        v=w.v
                        a,b=plus
                    elif len(plus)==3:
                        v=w.u
                        a,b=[i for i in range(5) if i not in plus]
                    else:
                        continue
                    s=w.s
                    base=(s[order[3],order[4]]*(l@v%p) if t<2 else s[order[2],order[3]]*(l@v%p)+s[order[0],order[1]]*(r@v%p))
                    num=int(base%p)*pow(int(s[a,b]),2,p)%p
                    parts[t]=(parts[t]+num*num*inv(den,p)*inv((2,4,4)[t],p))%p
                    counts[t]+=1
    return sum(parts)%p,counts,parts


def main():
    p=65537
    w=Generic(p,51)
    subset=(0,1)
    cut=compact_cut(w,subset)
    ref=w.reference([[q] for q in cut])
    for plus in ((0,1),(0,2),(3,4),()):
        e={i:w.u if i in plus else w.v for i in range(5)}
        n,A,B=physical(w,subset,cut,e,ref)
        m,c,parts=routed(w,subset,cut,plus)
        print('plus',plus,'KLT',n,'routed',m,'ratio',n*inv(m,p)%p if m else None,'terms',c,parts,flush=True)

if __name__=='__main__':
    main()

