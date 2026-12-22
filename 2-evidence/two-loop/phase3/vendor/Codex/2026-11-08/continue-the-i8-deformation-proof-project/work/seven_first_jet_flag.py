"""Little-invariant signed (7,5,4)-column tensors for the possible first normal jet."""
from itertools import combinations,combinations_with_replacement,product,permutations
import json,random
import numpy as np
import seven_fiveplane_boundary as F
p=1009;root=F.root
pm=np.array(F.group,dtype=np.int16)
sperm=np.array([(-1)**sum(x>y for i,x in enumerate(q) for y in q[i+1:]) for q in F.group],dtype=np.int64)
def chart(seed,dense=False):
    rng=np.random.default_rng(seed);J=np.kron(np.eye(7,dtype=int),F.K.J2)
    la=rng.integers(0,p,(2,7));ti=rng.integers(0,p,(2,5))@F.ker(la)%p
    Z=np.zeros((4,14),dtype=np.int64);Z[:2,::2]=la;Z[2:,1::2]=ti
    if dense:
        # A generic GL2 point of the chiral isotropic Grassmannian, for testing
        # the construction before imposing the five-plane block equations.
        for _ in range(5):
            a=rng.integers(0,p,14);Z=(Z+np.outer(Z@J@a%p,a))%p
    for i in range(3):
        m=F.ker(Z@J);z=rng.integers(0,p,len(m))@m%p;Z=np.vstack((Z,z))
    assert not np.any(Z@J@Z.T%p)
    return Z
def tables(Z):
    out={}
    for k in (7,5,4):
        tab=np.zeros(1<<14,dtype=np.int64)
        for g in combinations(range(14),k):tab[sum(1<<i for i in g)]=F.det(Z[:k,g])
        out[k]=tab
    return out
def configs():
    ways=list(combinations_with_replacement(range(3),2))
    for small in combinations(ways,4):
        for a,b in combinations_with_replacement(combinations_with_replacement(ways,2),2):
            d=[[*a],[*b],*[[t] for t in small]]
            counts=[[sum(x.count(s) for x in bb) for s in range(3)] for bb in d]
            if any(max(z)>2 for z in counts) or np.sum(counts,axis=0).tolist()!=[7,5,4]:continue
            if a==b:continue
            yield d
def formula(cfg):
    # All slots are initially listed by little label. After permuting seven
    # labels the reordering sign of a column depends only on multiplicities.
    counts=[[sum(pair.count(j) for pair in ps) for ps in cfg] for j in range(3)]
    phase=sperm.copy()
    for c in counts:
        for i,j in combinations(range(6),2):
            if c[i]*c[j]%2:phase*=np.where(pm[:,i]>pm[:,j],-1,1)
    pairs=[(i,*pr) for i,g in enumerate(cfg) for pr in g]
    crossed=sum(a!=b for i,a,b in pairs);terms={}
    for bits in product((0,1),repeat=crossed):
        it=iter(bits);slots=[[] for j in range(3)];c=2**(8-crossed)*(-1)**sum(bits)
        for h,a,b in pairs:
            v=0 if a==b else next(it)
            slots[a].append(2*h+v);slots[b].append(2*h+1-v)
        if any(len(set(s))!=len(s) for s in slots):continue
        c*=(-1)**sum(x>y for s in slots for i,x in enumerate(s) for y in s[i+1:])
        key=tuple(tuple(sorted(s)) for s in slots);terms[key]=terms.get(key,0)+c
    return phase,{k:c for k,c in terms.items() if c}
def value(cfg,tab):
    phase,terms=formula(cfg);ans=0
    for key,c in terms.items():
        val=phase
        for col in key:
            a=np.zeros(len(pm),dtype=np.int64)
            for v in col:a+=np.left_shift(1,(2*pm[:,v//2]+v%2).astype(np.int64))
            val=val*tab[len(col)][a]%p
        ans+=c*int(val.sum())
    return ans%p
def run():
    tabs=[tables(chart(631,b)) for b in (False,True)];data=[]
    for cfg in configs():
        z=[value(cfg,t) for t in tabs]
        if any(z):data.append(dict(config=cfg,values=z))
        if z[0]:break
    out=dict(prime=p,frames=['fourplane','free-IG4'],records=data)
    (root/'seven-first-jet-flag.json').write_text(json.dumps(out))
    print('flag witness',data[:3],flush=True)
if __name__=='__main__':run()
