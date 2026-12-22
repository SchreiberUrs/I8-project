"""Degree-twenty off-diagonal inverse-symbol ray of the coupled neutral CJS background."""
from fractions import Fraction as Q
from itertools import combinations
from hashlib import sha256
from pathlib import Path
from time import perf_counter
import json
from B10_neutral_fixture import (W,fixture,operator,ch,ff,boson,pmat,rawN,slash,fm,dot,np)

ORDER=20
K=(2,-1,3,2,1,1,2,3,4,1,5)
COMPACT=(-1,-2,-3,-5,-1,0,0,0,0,1,0)
KAPPA=Q(dot(K,K))-Q(dot(K,COMPACT)**2,16)+Q(K[-1]**2,3)
L=324*KAPPA.denominator
RAY_SCALE=int(KAPPA*L)
def action(op,x):
    rows,cols,data,sh=op
    y=np.zeros((sh[0],x.shape[1]),dtype=object)
    np.add.at(y,rows,data[:,None]*x[cols])
    return y

def run(spec,hs,F):
    dim={'FP':32,'RS':352,'boson':231}[spec]
    v=np.array([((j*47+j*j*3)%17)-8 for j in range(dim)],dtype=object)
    init=np.zeros((dim,ORDER+1),dtype=object);init[:,0]=v
    cur={0:init};stats=[1]+[0]*8
    zero=lambda:np.zeros((dim,ORDER+1),dtype=object)
    ids=range(8)
    if spec=='boson':
        M=[operator(boson(f,K)) for f in F]
        var=[operator(ch(boson(f,h))) for f,h in zip(F,hs)]
        directions=[[operator(boson(f,tuple(int(j==i) for j in range(11)))) for i in range(4)] for f in F]
        quadratic={(i,j):operator(ff(F[i],F[j])) for i,j in combinations(ids,2)}
    else:
        M=[operator(fm(f) if spec=='FP' else pmat(f)) for f in F]
        kinetic=slash if spec=='FP' else rawN
        N0=operator(kinetic(K))
    for size in range(1,9):
        for group in combinations(ids,size):
            key=sum(1<<i for i in group)
            shift=tuple(map(sum,zip(*(hs[i] for i in group))))
            assert dot(shift,shift)==0
            numer=zero()
            for i in group:
                other=cur.get(key^(1<<i))
                if other is None:continue
                if spec=='boson':
                    numer[:,1:]-=(L//18)*action(M[i],other[:,:-1])
                    term=action(var[i],other[:,:-2])
                    for j in range(4):
                        c=shift[j]-hs[i][j]
                        if c:term+=c*action(directions[i][j],other[:,:-2])
                    numer[:,2:]-=(RAY_SCALE*L//18)*term
                else:
                    numer+=action(M[i],other)
            if spec=='boson':
                for i,j in combinations(group,2):
                    other=cur.get(key^(1<<i)^(1<<j))
                    if other is not None:
                        numer[:,2:]-=(RAY_SCALE*L//9)*action(quadratic[i,j],other[:,:-2])
            elif numer.any():
                div=12 if spec=='FP' else 324
                tmp=zero()
                tmp[:,1:]=(L//div)*action(N0,numer[:,:-1])
                tmp[:,2:]+=(RAY_SCALE*L//div)*action(operator(kinetic(shift)),numer[:,:-2])
                numer=tmp
            if not numer.any():continue
            beta=2*L*dot(K,shift)
            for j in range(1,ORDER+1):numer[:,j]-=beta*numer[:,j-1]
            cur[key]=numer
            stats[size]+=1
    ref=json.loads((W/'B10-neutral-fixture.json').read_bytes())['results'][spec]
    group,component,_=ref['first_nonzero_by_degree'][str(2 if spec=='FP' else 4)]
    idx=sum(1<<i for i in group)
    sample=list(map(int,cur[idx][component,:]))
    assert sample[-1] and stats==ref['nonzero_subset_sources'],(spec,stats)
    dig=sha256();nz=0
    for mask,mat in sorted(cur.items()):
        dig.update(f'{mask}\n'.encode())
        rows,cols=np.nonzero(mat)
        nz+=len(rows)
        for i,j in zip(rows,cols):
            dig.update(f'{i},{j}={mat[i,j]}\n'.encode())
    return dict(nonzero_subsets=stats,nonzero_scalar_jet_entries=nz,all_vectors_sha256=dig.hexdigest(),
                sample_subset=group,sample_component=component,sample_taylor=list(map(str,sample)))

def main():
    tick=perf_counter();hs,F=fixture();res={}
    for spec in ('FP','RS','boson'):
        begin=perf_counter();res[spec]=run(spec,hs,F)
        print(spec,res[spec]['nonzero_scalar_jet_entries'],round(perf_counter()-begin,3),flush=True)
    dst=W/'B10-ray-parametrix.json'
    src=(Path(__file__),W/'B10_neutral_fixture.py',W/'B10-neutral-fixture.json',W/'B10-neutral-inverse.json')
    dst.write_text(json.dumps(dict(radial_order=ORDER,ray=K,kappa=str(KAPPA),scale_L=L,
       inverse_radial_parameter='1/r = kappa * L * z',seed='normalized free propagator initial vector as in B10 neutral fixture',
       physical_results=res,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in src}),indent=2)+'\n',encoding='utf-8')
    print(round(perf_counter()-tick,3),sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()

