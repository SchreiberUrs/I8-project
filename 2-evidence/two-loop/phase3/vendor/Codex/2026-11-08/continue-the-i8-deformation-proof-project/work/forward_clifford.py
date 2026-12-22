"""Exact transverse Spin(8) state-space test at a three-dimensional forward cut."""
from itertools import product,combinations
from functools import lru_cache
from pathlib import Path
from fractions import Fraction
import numpy as np
# Basic real isometries for Spin(8) triality. V is traced in a common basis.
def octs():
    triples=[(1,2,3),(1,4,5),(1,7,6),(2,4,6),(2,5,7),(3,4,7),(3,6,5)]
    mul=np.zeros((8,8,8),dtype=np.int64)
    for i in range(8):
        mul[0,i,i]=mul[i,0,i]=1
        if i:mul[i,i,0]=-1
    for a,b,c in triples:
        for x,y,z in [(a,b,c),(b,c,a),(c,a,b)]:
            mul[x,y,z]=1;mul[y,x,z]=-1
    return mul # indices v, s, c
T=octs()
Id=np.eye(8,dtype=np.int64)
def generators(C):
    assert len(C)==8
    for a,b in product(range(8),repeat=2):
        assert np.array_equal(C[a].T@C[b]+C[b].T@C[a],2*(a==b)*Id)
    return [np.block([[0*Id,x.T],[x,0*Id]]) for x in C]
Gs=generators([T[:,a,:].T for a in range(8)])
Gc=generators([T[:,:,a].T for a in range(8)])
I16=np.eye(16,dtype=np.int64)
G=[np.kron(g,I16) for g in Gs]+[np.kron(np.diag([1]*8+[-1]*8),g) for g in Gc]
keep=[16*i+j for i,j in product(range(16),repeat=2) if (i<8)==(j<8)]
# In the even subspace, 8 H=+8 on 56 internal C3, -8 on 28 dual vectors, 0 on the 44 graviton modes.
D=np.zeros((128,128),dtype=np.int64)
for i,j in product(range(8),repeat=2):
    D[8*i+j,8*i+j]-=4
    D[8*i+j,8*j+i]+=4
v=T.transpose(0,2,1).reshape(8,64)
assert np.array_equal(v@v.T,8*Id)
D[64:,64:]=8*np.eye(64,dtype=np.int64)-v.T@v
assert np.array_equal(D@D@D,64*D) and np.trace(D)==8*28
@lru_cache(None)
def operator(tags):
    # Compute only the signed permutation encoding the Clifford word.
    col=np.arange(256,dtype=np.int64);sg=np.ones(256,dtype=np.int64)
    for a in reversed(tags):
        r=G[a];dest=np.argmax(abs(r),axis=0)
        sg*=r[dest[col],col];col=dest[col]
    pos={k:i for i,k in enumerate(keep)}
    cols=np.arange(128);rows=[pos[col[k]] for k in keep]
    O=np.zeros((128,128),dtype=np.int64);O[rows,cols]=sg[keep]
    return O
def matchings(nums):
    if not nums:
        yield [];return
    for j in range(1,len(nums)):
        for tail in matchings(nums[1:j]+nums[j+1:]):
            yield [(nums[0],nums[j])]+tail
def cycles():
    for m in matchings(list(range(6))):
        adj={x:y for a,b in m for x,y in [(a,b),(b,a)]}
        if any(adj[i]==i+3 for i in range(3)):continue
        seq=[];i=0
        while not seq or i:
            seq.append((i%3,i>=3))
            i=adj[(i+3)%6]
        assert len(seq)==3
        yield sum((a<3)!=(b<3) for a,b in m),seq
CYCLES=list(cycles())
@lru_cache(None)
def local(tags,transpose):
    return (operator(tags).T if transpose else operator(tags))@D
def test(tags,u2):
    values={1:0,3:0}
    for assign in product(range(3),repeat=len(tags)):
        counts=[assign.count(i) for i in range(3)]
        if any(n%2 for n in counts):continue
        sign=(-1)**sum(a>b for i,a in enumerate(assign) for b in assign[i+1:])
        coeff=sign
        for w,n in zip(u2,counts):coeff*=w**(n//2)
        words=[tuple(x for x,a in zip(tags,assign) if a==i) for i in range(3)]
        for n,seq in CYCLES:
            a,b,c=[local(words[i],transpose) for i,transpose in seq]
            tr=int(np.sum((a@b)*c.T))
            assert tr%512==0
            values[n]+=coeff*(tr//512)
    return values
if __name__=='__main__':
    u2=(9,16,-25)
    for tags in [(),(0,1),(0,1,8,9),(0,1,10,11),(2,3,8,9)]:
        vals=test(tags,u2)
        print(tags,vals,'candidate',Fraction(vals[1]-vals[3],7),flush=True)
