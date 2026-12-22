"""Exact S6 matrix units and GL(5) restriction multiplicities on the spatial simplex."""
from ward_simplex_representations import *
from itertools import permutations,combinations_with_replacement
from functools import lru_cache
from flint import fmpz_mat

PERMS=list(permutations(range(6)))
ORDER=len(PERMS)

def shapes(n,length=6):
    def descend(left,ceiling,prefix):
        if not left:
            yield tuple(prefix);return
        if len(prefix)==length:return
        for i in range(min(left,ceiling),0,-1):
            yield from descend(left-i,i,prefix+[i])
    return list(descend(n,n,[]))

def generators(shape,p):
    boxes=[(i,j) for i,n in enumerate(shape) for j in range(n)]
    tabs=[]
    for order in PERMS:
        labels={cell:order[j] for j,cell in enumerate(boxes)}
        if any(labels[c]>=labels[v] for c in boxes for v in ((c[0]+1,c[1]),(c[0],c[1]+1)) if v in labels):continue
        tabs.append(tuple(sorted(boxes,key=labels.get)))
    ix={t:i for i,t in enumerate(tabs)};adj=[];d=len(ix)
    for i in range(5):
        g=np.zeros((d,d),np.int64)
        for j,t in enumerate(tabs):
            delta=(t[i+1][1]-t[i+1][0])-(t[i][1]-t[i][0])
            a=pow(delta,-1,p);g[j,j]=a
            u=list(t);u[i],u[i+1]=u[i+1],u[i];u=tuple(u)
            if u in ix:g[ix[u],j]=(1+a)%p
        adj.append(g)
    eye=np.eye(d,dtype=np.int64)
    assert all(np.array_equal(g@g%p,eye) for g in adj)
    for i in range(4):
        a,b=adj[i:i+2]
        assert np.array_equal((a@b%p)@a%p,(b@a%p)@b%p)
    return adj

@lru_cache(None)
def transforms(p):
    reps={}
    for shape in shapes(6):
        gen=generators(shape,p);d=len(gen[0])
        known={PERMS[0]:np.eye(d,dtype=np.int64)};queue=[PERMS[0]]
        for g in queue:
            for i in range(5):
                h=list(g);h[i],h[i+1]=h[i+1],h[i];h=tuple(h)
                if h in known:continue
                known[h]=known[g]@gen[i]%p;queue.append(h)
        reps[shape]=np.array([known[g] for g in PERMS])
    assert sum(x.shape[1]**2 for x in reps.values())==720
    return reps

@lru_cache(None)
def cycles(g):
    used=set();out=[]
    for j in range(6):
        if j in used:continue
        n=0
        while j not in used:used.add(j);n+=1;j=g[j]
        out.append(n)
    return tuple(sorted(out))

@lru_cache(None)
def schur_char(shape,cyc):
    n=max(shape)+len(shape);h=[1]+[0]*n
    for d in cyc:
        for j in range(d,n+1):h[j]+=h[j-d]
    h=[h[j]-(h[j-1] if j else 0) for j in range(n+1)]
    A=[[h[k] if (k:=shape[i]-i+j)>=0 else 0 for j in range(len(shape))] for i in range(len(shape))]
    return int(fmpz_mat(A).det())

def multiplicities(shape,p):
    result={};ch=np.array([schur_char(shape,cycles(g)) for g in PERMS],np.int64)
    for t,b in transforms(p).items():
        trace=b.trace(axis1=1,axis2=2)%p
        trace=np.where(trace>p//2,trace-p,trace)
        m=int(ch@trace);assert m%720==0
        result[t]=m//720
    assert sum(result[t]*transforms(p)[t].shape[1] for t in result)==int(ch[0])
    return result

