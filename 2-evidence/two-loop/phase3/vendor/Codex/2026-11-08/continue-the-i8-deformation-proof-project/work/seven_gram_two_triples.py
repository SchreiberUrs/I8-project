"""Full invariant two-triple/four-mass basis and its true Cartan restriction."""
from functools import cache
from itertools import combinations,permutations
from pathlib import Path
import json,random
import numpy as np
from seven_fiveplane_boundary import ker,det,es,ts,emap,tmap,K
from geometric_trace_map import rr

P=1009
TYPES=[(ts.index((0,1,2)),ts.index(b)) for b in ((3,4,5),(0,4,5),(0,1,5),(0,1,2))]


def upper():
    def subtrace(g,k):
        return sum(tuple(sorted(g[i] for i in a))==a for a in combinations(range(7),k))
    total=0
    for g in permutations(range(7)):
        h=list(range(7)); m=[1]; T=[]; a=[]
        for i in range(1,5):
            h=[g[x] for x in h]
            a.append(subtrace(h,2)-subtrace(h,1))
            T.append(subtrace(h,3)-subtrace(h,2))
            m.append(sum(m[-j]*a[j-1] for j in range(1,i+1))//i)
        total+=m[4]*(T[0]**2+T[1])//2
    assert total==78*5040
    return 78


def formal(count):
    rng=np.random.default_rng(19815)
    def samples(small,big):
        A=np.array([[int(set(x)<=set(y)) for y in big] for x in small])
        B=ker(A)
        assert len(B)==14
        return rng.integers(0,P,(count,14))@B%P
    return samples([(i,) for i in range(7)],es),samples(es,ts)


def fixture(seed,components=False):
    rng=np.random.default_rng(seed)
    O=np.array(K.J4)
    J=np.kron(np.eye(7,dtype=np.int64),K.J2)
    L=np.zeros((4,14),dtype=np.int64)
    biv=[]
    for i in range(7):
        a=rng.integers(0,P,4)
        b=rng.integers(0,P,3)@ker((a@O)[None,:])%P
        L[:,2*i:2*i+2]=np.array([a,b]).T
        biv.append([a[x]*b[y]-a[y]*b[x] for x,y in combinations(range(4),2)])
    B=ker(np.array(biv).T%P)
    if len(B)!=2:return None
    coeff=rng.integers(0,P,2)@B%P
    if any(v==0 for v in coeff):return None
    L[:,::2]=L[:,::2]*coeff%P
    assert not np.any(L@J@L.T%P)
    for i in range(7):assert L[:,2*i]@O@L[:,2*i+1]%P==0
    Z=L
    for _ in range(2):
        b=ker(Z@J)
        Z=np.vstack((Z,rng.integers(0,P,len(b))@b%P))
    assert not np.any(Z@J@Z.T%P)
    def values(tab,matrix):
        return np.array([det(matrix[:,[2*i+s for i in v for s in range(2)]]) for v in tab])
    M,T=values(es,L),values(ts,Z)
    assert all(sum(t for y,t in zip(ts,T) if set(x)<=set(y))%P==0 for x in es)
    return (M,T,L,Z) if components else (M,T)


class OrbitValues:
    def __init__(self,M,T):
        self.M=np.array([M[:,emap[:,i]] for i in range(21)],dtype=np.int16)
        self.T=np.array([T[:,tmap[:,i]]*T[:,tmap[:,j]]%P for i,j in TYPES],dtype=np.int16)

    def column(self,t,edges):
        v=self.T[t].astype(np.int64)
        for k in edges:
            v=v*self.M[k]%P
        return v.sum(axis=1)%P


def run():
    top=upper()
    tab=OrbitValues(*formal(top+6))
    basis={};patterns=[]
    rng=random.Random(90331)
    for trial in range(10000):
        t=rng.randrange(4)
        w=rng.choices(range(21),k=4)
        v=tab.column(t,w)
        for key,row in sorted(basis.items()):
            v=(v-v[key]*row)%P
        nz=np.flatnonzero(v)
        if len(nz):
            i=nz[0];basis[i]=v*pow(int(v[i]),-1,P)%P
            patterns.append((t,w))
        if len(basis)==top:break
    assert len(basis)==top
    del tab
    data=[];seeds=[]
    for seed in range(7991,8300):
        v=fixture(seed)
        if v is not None:
            data.append(v);seeds.append(seed)
        if len(data)==top+8:break
    tab=OrbitValues(*map(np.array,zip(*data)))
    mat=np.array([tab.column(t,w) for t,w in patterns]).T
    _,cs,rs=rr(mat,P)
    minor=det(mat[rs][:,cs])
    assert minor
    print('formal',top,'trials',trial+1,'true five-plane rank',len(cs),'minor',minor,flush=True)
    Path(__file__).with_name('seven-gram-two-triples.json').write_text(json.dumps(dict(
        formal=top,trials=trial+1,patterns=patterns,seeds=seeds,matrix=mat.tolist(),
        cols=list(map(int,cs)),rows=list(map(int,rs)),minor=int(minor))))


if __name__=='__main__':
    run()
