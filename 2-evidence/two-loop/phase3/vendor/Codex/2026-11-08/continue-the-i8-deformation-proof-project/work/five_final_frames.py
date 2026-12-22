"""Small integral four-plane flags for a deterministic characteristic-zero identity test."""
from itertools import combinations
import json,numpy as np
import five_complete_jets as J
import geometric_flag_basis as F
from three_dimensional_trace import parity
K=J.K;root=F.root
def frame(seed):
    rng=np.random.default_rng(seed);A=rng.integers(-3,4,(2,6)).astype(object);T=rng.integers(-3,4,(2,6)).astype(object)
    piv=np.array([[1,1],[0,1]],dtype=object);iv=np.array([[1,-1],[0,1]],dtype=object)
    A[:,:2]=piv;T[:,2:4]=piv;T[:,:2]=(-iv@A[:,2:]@T[:,2:].T).T
    a,b=A;ac,bc=T;k=a*ac
    if not all(k):return
    f=np.zeros(6,dtype=object);i,j=4,5;f[i]=k[j];f[j]=-k[i]
    c=0*f;c[:2]=iv@np.array([0,k@(f*f)],dtype=object)
    U=np.zeros((3,4,12),dtype=object);U[0,:2,::2]=A;U[0,2:,1::2]=T
    U[1,1,1::2]=ac*f;U[1,3,::2]=a*f;U[2,3,1::2]=c
    P=np.zeros((6,2),dtype=object);P[4:]=np.eye(2,dtype=int);P[:2]=-iv@A[:,4:]
    N=0*P;N[4:]=np.eye(2,dtype=int);N[2:4]=-iv@T[:,4:]
    D=np.zeros((12,4),dtype=object);D[::2,:2]=P;D[1::2,2:]=N
    KK=np.eye(12,dtype=int)[:,[0,2,5,7]].astype(object)
    assert not np.any(U[0]@D) and np.array_equal(D.T@K.Ji@D,K.JR)
    br=lambda m:m[0,:,None]*m[1,None,:]-m[1,:,None]*m[0,None,:]
    masses=-br(A)*br(T)
    if any(not sum(masses[e] for e in combinations(h,2)) for h in J.tri[:10]):return
    pp=A[0]*T[0];h=np.vstack((pp,A[0]*T[1],A[1]*T[0],A[1]*T[1],pp*f))[:,:5]
    if not J.C.det5(np.array(h%1009,dtype=np.int64),1009):return
    return U,KK,D,A,T,P
def flag_samples(seeds,p):
    vals={k:[] for k in (2,3,4)}
    for s in seeds:
        _,_,_,A,T,P=frame(s);A=np.array(A%p,dtype=np.int64);T=np.array(T%p,dtype=np.int64)
        br=lambda m:m[0,:,None]*m[1,None,:]-m[1,:,None]*m[0,None,:]
        g,st=br(A),br(T);u2=[st[v] for v in F.minors[2]];u4=[parity(z+c)*g[c] for z in F.minors[4] for c in [tuple(sorted(set(range(6))-set(z)))]]
        for q in range(9):
            v=np.array((P[:,0]+q*P[:,1])%p,dtype=np.int64);u3=[st[i,j]*v[h]+st[j,h]*v[i]+st[h,i]*v[j] for i,j,h in F.minors[3]]
            for k,v0 in ((2,u2),(3,u3),(4,u4)):vals[k].append(v0)
    return {k:np.array(v)%p for k,v in vals.items()}
def main():
    seeds=[];k=400
    while len(seeds)<26:
        if frame(k) is not None:seeds.append(k)
        k+=1
    p=1009;ws=flag_samples(seeds,p);rng=np.random.default_rng(81455)
    records=json.loads((root/'five-jet-flag-bounds.json').read_text());res=[]
    for rec in records[:2]:
        j=rec['j']
        for r in rec['types']:
            lam=tuple(r['shape']);piv={};tabs=[]
            for it in range(16000):
                t=F.tableau(lam,r['c'],rng);v=F.sg[None,:].astype(np.int64) if r['sign'] else np.ones((1,720),dtype=np.int64)
                for z in t:v=v*F.signs[z][None,:]*ws[len(z)][:,F.maps[z]]%p
                v=v.sum(axis=1)%p
                for z,w in piv.items():v=(v-v[z]*w)%p
                ix=np.flatnonzero(v)
                if len(ix):
                    ix=int(ix[0]);piv[ix]=v*pow(int(v[ix]),-1,p)%p;tabs.append(t)
                if len(piv)==r['dimension']:break
            assert len(piv)==r['dimension'],(r,len(piv))
            res.append(dict(j=j,n=r['n'],a=r['a'],b=r['b'],rows=list(piv),tableaux=tabs))
    used={j:sorted({seeds[k//9] for v in res if v['j']==j for k in v['rows']}) for j in (0,1)}
    print('determining frame counts',[(j,len(s)) for j,s in used.items()],flush=True)
    (root/'five-final-injection.json').write_text(json.dumps(dict(frames=seeds,used=used,records=res),separators=(',',':')))
if __name__=='__main__':main()
