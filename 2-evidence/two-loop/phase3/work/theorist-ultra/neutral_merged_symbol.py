"""Resolve the discharged propagating return K(h_i+h_j) from the two endpoint evaluations in the released binary."""
from collections import Counter
from functools import lru_cache
from itertools import combinations,permutations
from math import gcd,prod,lcm
from fractions import Fraction as Q
from hashlib import sha256
from time import monotonic
import gzip,json,sys
import numpy as np
from neutral_pair_space import hc,H,M,coordinates,DIRECTIONS,unit,determinant,cov

HS=[h for h,n in zip(H,M) for _ in range(n)]
IDS=[i for i,n in enumerate(M) for _ in range(n)]
P=np.array(list(permutations(range(6))),dtype=int)
pairtypes=list(combinations(range(6),2))
def gz(name):
    with hc.ZipFile(hc.FIX) as z:return json.loads(gzip.decompress(z.read(name+".json.gz")))
def graphs():
    with hc.ZipFile(hc.FIX) as z:return np.array([list(map(int,r.split())) for r in z.read("sparse-graphs.txt").splitlines()],dtype=int).reshape((-1,6,2))
@lru_cache(None)
def det(a,b,c,d):return determinant((a,b,c,d))
def readouts(fixtures,pairtype):
    pp=[(i,j) for i,j in combinations(range(8),2) if (IDS[i],IDS[j])==pairtype]
    partial=[]
    for i,j in pp:
        rest=[t for t in range(8) if t not in (i,j)]
        h=[HS[a] for a in rest]
        aa=np.array([[coordinates(HS[k],v[k]) for k in rest] for _,_,v in fixtures],dtype=np.int64)
        d=np.array([det(HS[i],tuple(v[i]),HS[j],tuple(v[j])) for _,_,v in fixtures],dtype=np.int64)
        X=d[:,None]
        for t in range(6):X=(X[:,:,None]*aa[:,t,None,:]).reshape(len(aa),-1)
        partial.append(X)
    return [IDS[k] for k in rest],sum(partial)

def features(hindex,w,G):
    h=[H[i] for i in hindex]+[w]
    alphabet=[]; vn=np.zeros((6,7,7),dtype=np.int64);scale=vn.copy()
    for i,ids in enumerate(hindex):
        seen={}
        for j in range(7):
            for k in range(7):
                u=tuple(det(h[i],unit(a),h[j],h[k]) for a in DIRECTIONS[ids])
                g=gcd(*u)
                if not g:continue
                if next(v for v in u if v)<0:g=-g
                v=tuple(a//g for a in u)
                if v not in seen:seen[v]=len(seen)
                vn[i,j,k]=seen[v];scale[i,j,k]=g
        alphabet.append(list(seen))
    radices=[len(a) for a in alphabet];step=np.array([prod(radices[:i]) for i in range(6)],dtype=np.int64)
    pp=np.column_stack((P,np.full(len(P),6,dtype=int)))
    code=np.zeros((720,len(G)),np.int64); coeff=np.ones_like(code)
    for t in range(6):
        i=pp[:,t,None];j=pp[:,G[:,t,0]];k=pp[:,G[:,t,1]]
        code+=vn[i,j,k]*step[i];coeff*=scale[i,j,k]
    rr,cc=np.nonzero(coeff);flags=coeff[rr,cc];keys=code[rr,cc]
    compact,ix=np.unique(keys,return_inverse=True)
    # Only observed (graph, product of six linear forms) combinations are stored.
    vv,ix1=np.unique(ix*len(G)+cc,return_inverse=True)
    counts=np.zeros(len(vv),np.int64);np.add.at(counts,ix1,flags)
    live=counts!=0; vv=vv[live]; counts=counts[live]
    code,vmap=np.unique(vv//len(G),return_inverse=True);keys=compact[code]
    ixg=vv%len(G)
    # For each surviving key, build its exact integral six-factor coefficient tensor.
    word=np.ones((len(keys),1),np.int64)
    for i,a in enumerate(alphabet):
        if not len(keys):break
        axes=np.asarray(a,dtype=np.int64)[keys//step[i]%radices[i]]
        word=(word[:,:,None]*axes[:,None,:]).reshape(len(keys),-1)
    local=np.zeros((len(G),729),np.int64)
    # Grouping by graph uses each sparse multiplicity exactly once.
    for g in np.unique(ixg):
        hits=np.flatnonzero(ixg==g);local[g]=counts[hits]@word[vmap[hits]]
    return local.T,(len(keys),len(vv),len(rr))

def values(fixtures,G,verbose=False):
    Y=np.zeros((len(fixtures),len(G)),np.int64); ends=np.zeros_like(Y)
    for tt in pairtypes:
        ids,X=readouts(fixtures,tt);a,b=[H[i] for i in tt]; q=tuple(v+w for v,w in zip(a,b))
        D=[]
        for w in (q,a,b):
            loc,counts=features(ids,w,G);D.append(loc)
        # Double matrix multiplication is exact here because the absolute sum for every entry is <2^53.
        for loc,out in [(D[0],Y),(D[1]+D[2],ends)]:
            assert int(abs(X).max())*int(abs(loc).max())*729<2**53
            t=X.astype(float)@loc.astype(float); assert np.array_equal(t,t.astype(np.int64))
            out+=t.astype(np.int64)
        if verbose:print("pair",tt,"max cumulative",int(abs(Y).max()),flush=True)
    return Y,ends

def main():
    for file,pin in hc.PINS.items():assert sha256(file.read_bytes()).hexdigest()==pin
    fx=hc.archive(hc.FIX,"compact-fixed-reference-tests.json"); G=graphs(); st=monotonic()
    if "--small" in sys.argv:
        n=4; sel=list(range(12))+[100,257,512,786]
    else:n=len(fx["fixtures"]);sel=list(range(len(G)))
    Y,ends=values(fx["fixtures"][:n],G[sel],True)
    loc=gz("local-data");ref=np.array(loc["binary"],np.int64)[:n,sel]
    print("first merged, endpoints, reference",Y[0,:6],ends[0,:6],ref[0,:6],flush=True)
    assert np.array_equal(Y-ends,ref)
    if n==len(fx["fixtures"]):
        if "--save" in sys.argv:np.savez_compressed(hc.HERE/"neutral-merged-symbol.npz",merged=Y,endpoints=ends)
        for p in (1009,1013):
            print("ranks",p,cov.rank(Y,p),cov.rank(ends,p),cov.rank(ref,p),flush=True)
    print("replayed",Y.shape,"seconds",round(monotonic()-st,2),flush=True)
if __name__=="__main__":main()

