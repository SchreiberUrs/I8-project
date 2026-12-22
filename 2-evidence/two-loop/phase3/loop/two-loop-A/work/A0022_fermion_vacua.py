"""Cyclic Clifford test on pure physical hard gravitini, all metric/form endpoint gauge quotients included."""
from functools import cache
from itertools import combinations,product
from math import gcd
from time import perf_counter
import json
import physical_gravitino_cut
import numpy as np
from flint import fmpq_mat,fmpz_mat
from A0012_physical_kernels import free
from A0021_fixture import eta,dual,mom,dot
from A0022_rank_three_waves import point
from A0013_angular_transfer import controls
E=np.eye(11,dtype=np.int64);d32=np.eye(32,dtype=np.int64);Z=0*d32
G=[a.toarray() for a in free()[1]]
# B(eps,t) is invertible. Omit the common transformation B only on the pure fermion blocks if also
# expressing their input in spinor coordinates: rows chi^T Gamma^T B^T pair with eps; H,C use eps directly.
from A0012_physical_kernels import G as Lib
B=np.array([[int(Lib['bil']({i:1},{j:1})) for j in range(32)] for i in range(32)],dtype=np.int64)
def sl(p):return sum((int(a)*g for a,g in zip(p,G) if a),start=Z.copy())
def transverse(p):
    choices=[]
    for i,j in combinations([0,1,5,6],2):
        if dual[i]==j:continue
        t=p[dual[j]]*E[i]-p[dual[i]]*E[j]
        if not np.any(t) or fmpq_mat([p.tolist(),t.tolist()]).rank()!=2:continue
        if not choices or dot(t,choices[0]):choices.append(t)
        if len(choices)==2:return choices
    raise ValueError(p)
def independent(A):
    M,r=fmpq_mat(A.T.tolist()).rref();idx=[next(j for j in range(M.ncols()) if M[i,j]) for i in range(r)]
    assert len(idx)==8,r
    return A[idx]
def formula(p,kind,pattern,extra):
    indices=[x if s>0 else dual[x] for x,s in zip((4,2,3),pattern)]
    sign=pattern[0];q=p.tolist();pivot=next(i for i,v in enumerate(p) if v)
    v=E[indices[0]]
    if kind=='H':
        rec=[int(v[i])*G[indices[0]]@sl(p) for i in range(11)]
    elif kind=='C':
        dirs=[p]+[E[i] for i in indices];mats=[sl(x) for x in dirs];F=mats[0]@mats[1]@mats[2]@mats[3];rec=[]
        for i in range(11):
            I=Z.copy()
            for a in range(4):
                if dirs[a][i]:
                    t=d32
                    for j,M in enumerate(mats):
                        if j!=a:t=t@M
                    I+=int(dirs[a][i])*(-1)**a*t
            rec.append(G[dual[i]]@F-3*I)
    else:
        b=E[indices['Sxy'.index(kind)]];T=sl(p)
        for i in indices:T=T@G[i]
        T=T@sl(transverse(p)[extra]);nz=np.flatnonzero(np.any(T,axis=0));assert len(nz)
        chi=T[:,nz[0]];chi=chi//gcd(*map(int,chi));assert not np.any(sl(p)@chi) and not np.any(sl(b)@chi)
        for i,m in zip(indices,pattern):assert not np.any(G[i]@chi)
        select=np.array([int(p[pivot])*E[i]-int(p[i])*E[pivot] for i in range(11) if i!=pivot])
        assert not np.any(select@p)
        gs=[sl(eta@a) for a in select];b0=select@b
        # Project each output index to V/<p> using the full quotient. No loss of physical polarizations.
        v1=[B@g@chi for g in gs];v2={(i,j):B@((gs[i]@gs[j]-gs[j]@gs[i])@chi) for i,j in combinations(range(10),2)}
        rows=[b0[i]*v1[j]+b0[j]*v1[i] for i in range(10) for j in range(i,10)]
        rows.extend(b0[i]*v2[j,k]-b0[j]*v2[i,k]+b0[k]*v2[i,j] for i,j,k in combinations(range(10),3))
        return independent(np.stack(rows))
    return independent(np.concatenate([int(p[pivot])*rec[i]-int(p[i])*rec[pivot] for i in range(11) if i!=pivot]))
def find(ps):
    @cache
    def block(i,kind,pat,ext):return formula(ps[i],kind,pat,ext)
    plans=[];sames=((1,1,1),(-1,-1,-1))
    for a,b in [('S','S'),('x','x'),('S','x'),('S','C'),('x','C'),('S','H'),('x','H'),('C','H')]:
        A,B0=sames
        for tag,Q,R in [('same',A,B0),('flip',(1,-1,-1),(-1,1,1))]:
            if b=='H' and tag=='flip':continue
            labels=[(a,A),(a,B0),(b,Q),(b,R)]
            opt=[(0,1) if k in 'Sxy' else (0,) for k,q in labels];res=None
            for ex in product(*opt):
                m=np.concatenate([block(i,k,q,e) for i,((k,q),e) in enumerate(zip(labels,ex))])
                z=int(fmpz_mat(m.tolist()).det())
                if z:res=[ex,str(z)];break
            pat=[]
            for k,q in labels:
                fac={'H':(4,0,0),'C':(2,2,2),'S':(3,1,1),'x':(1,3,1),'y':(1,1,3)}[k]
                pat.append(tuple(v*t for v,t in zip(fac,q)))
            plans.append(dict(chart=a+b+tag,word=''.join(k if k in 'HC' else 'S' for k,q in labels),weights=pat,construction=labels,witness=res))
    return plans
def main():
    controls();st=perf_counter();rows=[]
    for r,seed,ps in [(3,s,point(9,s)[0]) for s in [128,622]]+[(4,0,mom()[1])]:
        rows.append(dict(rank=r,seed=seed,momenta=[p.tolist() for p in ps[:4]],charts=find(ps)))
    print(json.dumps(dict(sites=rows,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
