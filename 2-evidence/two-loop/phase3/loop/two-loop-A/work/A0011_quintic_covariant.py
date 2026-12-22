"""Lorentz-polynomial quintic starts in the real five-dimensional tester convention.
The physical three-span stabilizer fixes the relative Cayley sign."""
from A0011_soft_pencil import det4,cofactor
import A0011_quintic_cut as old
from A0011_quintic_cut import T,S,N,J,O,Q,weights,coeff,canon,W,controls,Random
from A0011_quartic_pole import fixture
from pathlib import Path
from hashlib import sha256
from itertools import combinations
from math import prod
from types import FunctionType
import numpy as np,json
def physical_coeff(l,t):
    return [(a,b,-c) for a,b,c in coeff(l,t)]
pair_canon=FunctionType(old.pair.__code__,dict(old.__dict__,coeff=physical_coeff),'pair_canon',old.pair.__defaults__)
def polar(A):
    return sum((A[0,i]+A[i,0])*(A[j,k]+A[k,j]) for i,j,k in ((1,2,3),(2,1,3),(3,1,2)))/12
def five(P,rows):
    blocks=np.hsplit(P,5);ed=list(combinations(range(5),2))
    ss={e:-det4(np.column_stack([blocks[i] for i in e])) for e in ed}
    def s(a,b):return ss[min(a,b),max(a,b)] if a!=b else 0
    s2=sum(v*v for v in ss.values());d=len(rows[0]);assert all(len(r)==d for r in rows)
    if d!=1:
        assert d in (0,2)
        G=np.empty((4,4),dtype=object)
        for i,j in np.ndindex(G.shape):G[i,j]=s(i,j)
        gs=det4(G)*s2;m=0
        for (i,j),z in ss.items():
            x,y,w=[n for n in range(5) if n not in (i,j)]
            m+=z**3*s(x,y)*s(y,w)*s(w,x)
        if d==0:return [-8*gs,-Q(8,3)*m]
        vol=prod(a@T.little(5)@b for a,b in rows)
        return [-gs*vol/2,-m*vol/6]
    aug=[np.vstack((P,r[0])) for r in rows];Wn=[{e:cofactor(a,*e) for e in ed} for a in aug]
    def form(e,k):
        a=np.empty((4,2),dtype=object)
        for h,(p,n) in enumerate(zip(aug,Wn)):a[h]=n[e]@p[:,2*k:2*k+2]
        return a
    y=form((0,1),3)@J@form((0,2),3).T
    ans0=6*s2*polar(y);ans1=0
    for (i,j),sij in ss.items():
        a,b,c=[n for n in range(5) if n not in (i,j)]
        u=form((i,j),a);v=form((i,j),b)
        X=u@J@blocks[a].T@O@blocks[b]@J@v.T
        ans1+=sij*polar(X)
    return [ans0,ans1]
def sew_aligned(s,c,b,spect,aligned):
    # 'aligned' has first two blocks on identical first spinor s.
    # Passing differences into the detectors eliminates selection denominators.
    child=np.column_stack((s,c+b,spect));d=len(aligned[0])-1;t=-((c@O@b)**2)*Q(4)**(d-1);out=[]
    for ar in aligned:
        ds=[r[0]-r[2] for r in ar]
        h=next((i for i,a in enumerate(ds) if a),None)
        if h is None:return [0,0]
        f=ds[h];t*=(-1)**h*f
        rr=[]
        for i,r in enumerate(ar):
            if i==h:continue
            w=r-ar[h]*(ds[i]/f)
            u=np.concatenate(([w[0],w[1]+w[3]],w[4:]))
            assert not any(child@T.little(5)@u)
            rr.append(u)
        out.append(rr)
    return [t*v for v in five(child,out)]
def pair(P,rows):
    a,b=T.block(P,0),T.block(P,1);h=S.P.kernel(np.column_stack((a,-b)))[0]
    g=[]
    for x in (h[:2],h[2:]):
        y=[0,Q(1)/x[0]] if x[0] else [-Q(1)/x[1],0]
        g.append(np.column_stack((x,y)))
    s,c=(a@g[0]).T;ss,b1=(b@g[1]).T;assert np.array_equal(s,ss)
    def align(r):return np.concatenate((r[:2]@g[0],r[2:4]@g[1],r[4:]))
    return sew_aligned(s,c,b1,P[:,4:],[[align(r) for r in v] for v in rows])
def stabilizer():
    l=[tuple(map(Q,r)) for r in [(7,0),(0,7),(6,-2),(-2,3),(-3,-6)]];sign=[1,1,-1,-1,-1]
    t=[tuple(v*s for v in q) for s,q in zip(sign,l)]
    rv=T.c4.residual_vector(l,t);v=next(w for w in T.c4.dual(l,t) if T.c4.dot(rv,w))
    R=np.zeros((2,10),dtype=object);R[0,::2]=rv;R[1,1::2]=T.m.scale(v,1/T.c4.dot(rv,v))
    c,s=Q(3,5),Q(4,5);H=np.zeros((10,10),object);P=T.four(l,t);I=np.eye(2,dtype=int)
    g=np.block([[c*I,s*I],[-s*I,c*I]])
    for i,h in enumerate(sign):H[2*i:2*i+2,2*i:2*i+2]=[[c,-s*h],[s*h,c]]
    assert np.array_equal(g@P@H,P) and np.array_equal(g.T@O@g,O)
    ans=[]
    for u in (R[0],R[0]@H):
        p=u@T.little(5)@R.T@(-J);rows=[[p]]*4;w=weights(rows);v=five(P,[[u]]*4)
        def get(cf):return [sum(c*a for c,a in zip(col,w)) for col in cf]
        assert v==get(physical_coeff(l,t))
        ans.append([list(map(str,z)) for z in (p,v,get(coeff(l,t)),T.fivebody(l,t,rows))])
    assert ans[0][1]==ans[1][1] and ans[0][2]!=ans[1][2] and ans[0][3]==ans[1][3]
    return ans
def main():
    controls();records=[]
    for seed in (132,137,142):
        P=fixture(seed);ker=S.P.kernel(P@T.little(6));rng=Random(seed)
        for d in (1,2,3):
            rows=[[np.array([rng.randint(-4,4) for _ in ker],dtype=object)@ker for _ in range(d)] for __ in range(4)]
            v=pair(P,rows);assert v==pair_canon(P,rows)==pair_canon(P,rows,True),(seed,d,v,pair_canon(P,rows))
            if d!=2:assert v==[-x for x in old.pair(P,rows)]
            for h in range(4):
                for k in range(d):rows[h][k]=rows[h][k]+Q(3,7)*P[(h+k)%4]
            assert v==pair(P,rows)
            records.append(dict(seed=seed,degree=d,corrected=list(map(str,v))))
    return dict(stabilizer=stabilizer(),pair_reads=records,sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in
          (Path(__file__),W/'A0011_quintic_cut.py',W/'A0011_soft_pencil.py')})
if __name__=='__main__':print(json.dumps(main(),indent=1))

