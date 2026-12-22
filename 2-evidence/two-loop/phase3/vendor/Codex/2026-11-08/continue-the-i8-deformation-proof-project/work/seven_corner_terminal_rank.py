"""Explicit terminal images in the chiral quadratic detector complex, evaluated on IG flags."""
from itertools import combinations,permutations
from pathlib import Path
import json,random,sys
import numpy as np

root=Path(__file__).resolve().parent
p=1009
edges=list(combinations(range(7),2))
group=np.array(list(permutations(range(7))),dtype=np.int32)
emap=np.array([[edges.index(tuple(sorted((g[i],g[j])))) for g in group] for i,j in edges],dtype=np.int32)
J=np.kron(np.eye(7,dtype=int),[[0,1],[-1,0]])


def frame(seed):
    rng=np.random.default_rng(seed)
    z=np.zeros((5,14),dtype=np.int64)
    for i in range(5):z[i,2*i]=1
    for _ in range(17):
        u=rng.integers(0,p,14)
        z=(z+np.outer(z@J@u%p,u))%p
    return z


def ingredients(z):
    a,b=z[:,::2].T,z[:,1::2].T
    B=(a[:,:,None]*b[:,None,:]-b[:,:,None]*a[:,None,:])%p
    h=[]
    for i,j in edges:
        v=[]
        for k in range(5):
            ids=[d for d in range(5) if d!=k]
            r,s,t,u=ids
            v.append((-1)**k*(B[i,r,s]*B[j,t,u]-B[i,r,t]*B[j,s,u]+B[i,r,u]*B[j,s,t]+
                                B[j,r,s]*B[i,t,u]-B[j,r,t]*B[i,s,u]+B[j,r,u]*B[i,s,t])%p)
        h.append(v)
    return np.array(h),B


def values(z):
    h,B=ingredients(z)
    xx=(h@B@h.T%p).transpose(1,0,2)
    return h[:,4],B[:,0,1],xx.reshape(-1)


def sample(rng):
    i=rng.randrange(21);j=rng.randrange(21)
    if i==j:return None
    ks=sorted(set(range(7))-set(edges[i])-set(edges[j]))
    c=rng.choice(ks)
    return i,c,j,rng.randrange(7),[rng.randrange(21) for _ in range(4)]


def run(n=216,limit=3000):
    masses,ghost,x=map(np.asarray,zip(*(values(frame(8219+k)) for k in range(n))))
    # Fast contiguous access to each term over all independent evaluation flags.
    masses,ghost,x=[np.ascontiguousarray(v.T,dtype=np.int16) for v in (masses,ghost,x)]
    rng=random.Random(9217);piv={};cert=[]
    for count in range(limit):
        pat=sample(rng)
        if pat is None:continue
        i,c,j,q,es=pat
        ids=(emap[i]*7+group[:,c])*21+emap[j]
        fs=[ids,group[:,q],*(emap[t] for t in es)]
        # Compress label stabilizers before multiplying the orbit monomial.
        keys,cts=np.unique(np.stack(fs,axis=1),axis=0,return_counts=True)
        val=x[keys[:,0]].astype(np.int32)*ghost[keys[:,1]]%p
        for k in range(4):
            val=val*masses[keys[:,k+2]]%p
        row=(cts@val)%p
        for col,v in piv.items():
            if row[col]:row=(row-row[col]*v)%p
        pos=np.flatnonzero(row)
        if len(pos):
            j=int(pos[0]);factor=int(row[j]);piv[j]=row*pow(factor,-1,p)%p
            cert.append(dict(pattern=pat,pivot=j,unit=factor))
            if len(cert)%20==0:print('terminal image rank',len(cert),count,flush=True)
        if len(cert)==207:break
        if count%100==0 or len(cert)==207:
            (root/'seven-corner-terminal-progress.json').write_text(json.dumps(dict(rank=len(cert),tried=count)))
    (root/'seven-corner-terminal-rank.json').write_text(json.dumps(dict(prime=p,frames=n,rank=len(cert),certificate=cert)))
    print('terminal images',len(cert),flush=True)


if __name__=='__main__':run(*map(int,sys.argv[1:]))
