"""Exact physical Spin(7) sectors of the 256-state normal-graded eleven-dimensional multiplet."""
from ward_hard_triplet import *
from flint import fmpz_mat
from functools import lru_cache

SECTORS=[
    [('scalar','H',(0,0,0),1)],
    [('spinor','S',(1,1,1),8)],
    [('vector','H',(2,0,0),7),('adjoint','C',(2,2,0),21)],
    [('spinor','S',(1,1,1),8),('vector_spinor','S',(3,1,1),48)],
    [('scalar','H',(0,0,0),1),('traceless_metric','H',(4,0,0),27),('vector','C',(2,0,0),7),('three_form','C',(2,2,2),35)]
]
SECTORS=SECTORS+list(reversed(SECTORS[:-1]))
def leg_masks(d):return [m for m in range(256) if m.bit_count()==d]
def spatial_weight(m):return tuple(sum(w[i] for j,w in enumerate(WEIGHTS) if m>>j&1) for i in range(3))

def spin_generators():
    occ=[sum(1<<k for k in range(3) if w[k]>0) for w in WEIGHTS]
    up=[np.zeros((8,8),np.int64) for _ in range(3)]
    for j,x in enumerate(occ):
        for k in range(2):
            if x>>k&1 or not x>>(k+1)&1:continue
            y=x^(1<<(k+1));sg=(-1)**((x&((1<<(k+1))-1)).bit_count()+(y&((1<<k)-1)).bit_count())
            up[k][occ.index(y^(1<<k)),j]=sg
        if not x>>2&1:
            up[2][occ.index(x^4),j]=(-1)**(x.bit_count()+(x&3).bit_count())
    return up

@lru_cache(None)
def generators(d):
    ms=leg_masks(d);ix={m:i for i,m in enumerate(ms)};out=[]
    for g in spin_generators():
        A=np.zeros((len(ms),len(ms)),np.int64)
        for src,m in enumerate(ms):
            for i,j in zip(*np.nonzero(g)):
                i,j=int(i),int(j)
                if not m>>j&1 or m>>i&1:continue
                h=m^(1<<j)
                sg=(-1)**((m&((1<<j)-1)).bit_count()+(h&((1<<i)-1)).bit_count())
                A[ix[h^(1<<i)],src]+=sg*g[i,j]
        out.append(A)
    return out

@lru_cache(None)
def physical_blocks(d,p):
    ms=leg_masks(d);G=generators(d);blocks=[]
    for name,field,highest,dim in SECTORS[d]:
        select=[j for j,m in enumerate(ms) if spatial_weight(m)==highest]
        K,n=fmpz_mat(np.vstack([g[:,select] for g in G]).tolist()).nullspace();assert n==1,(d,name,n)
        a=np.zeros(len(ms),np.int64);a[select]=[int(K[j,0]) for j in range(len(select))]
        echelon={};ind=[]
        def add(v):
            norm=math.gcd(*map(int,v))
            if not norm:return
            v=v//norm
            rem=v%p
            for pivot in sorted(echelon):rem=(rem-rem[pivot]*echelon[pivot])%p
            if np.any(rem):
                k=int(np.flatnonzero(rem)[0]);echelon[k]=rem*pow(int(rem[k]),-1,p)%p;ind.append(v)
        add(a)
        for v in ind:
            for g in G:add(g.T@v)
        assert len(ind)==dim,(d,name,len(ind))
        blocks.append((name,field,np.column_stack(ind)))
    A=np.column_stack([b for _,__,b in blocks])
    assert A.shape==(len(ms),len(ms))
    I=np.array(nmod_mat((A%p).tolist(),p).inv().tolist(),np.int64)
    assert np.array_equal(I@A%p,np.eye(len(ms),dtype=np.int64))
    return blocks,I

def main():
    for d in range(9):
        bs,_=physical_blocks(d,65521);print(d,[(k,s,b.shape[1]) for k,s,b in bs])
if __name__=='__main__':main()

