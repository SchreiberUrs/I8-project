"""CJS commuting SUSY-ghost neutral runs on the actual eight neutral legs.
Verify the physical 32-square Clifford transfer on every polarization basis
and every loop-coordinate axis. Contract the actual signed tensor with the
disjoint two-flux determinants. No integrals or modular zero tests.
"""
from collections import Counter
from functools import cache
from itertools import combinations,product
from pathlib import Path
from hashlib import sha256
from time import perf_counter
import json
from A0012_actual_fp import fm,slash,unit,form,vec,exterior,vp,chart,np
from A0012_nine_plane import qmatrix
from A0013_angular_transfer import controls

def matchings(labels):
    if not labels:
        yield ();return
    a,*tail=labels
    yield from matchings(tail)
    for j,b in enumerate(tail):
        for q in matchings(tail[:j]+tail[j+1:]):
            yield ((a,b),)+q

def remove_axis(T,labels,i,j,M):
    a=labels.index(i);b=labels.index(j)
    U=np.tensordot(T,M,axes=((a,b),(0,1)))
    return U,tuple(k for k in labels if k not in (i,j))

def contract_all(base,dets):
    live=Counter();zero=Counter();rows={};pack=sha256()
    for pairs in matchings(list(range(8))):
        U=base;labels=tuple(range(8))
        for i,j in pairs:U,labels=remove_axis(U,labels,i,j,dets[i,j])
        v=list(map(int,np.asarray(U,dtype=object).ravel()))
        tag=' '.join(f'{i}{j}' for i,j in pairs)
        count=sum(bool(a) for a in v)
        rows[tag]=count
        pack.update((tag+':'+','.join(map(str,v))+'\n').encode())
        (live if count else zero)[len(pairs)]+=1
    return dict(live=live,zero=zero,support=rows,sha256=pack.hexdigest())

def main():
    controls();t=perf_counter();H,_,_=chart();fs,ws=vp.load_public()
    H=[tuple(h[:4]) for h in H[:8]]
    axes=[[unit(4,k) for k in range(4) if k!=next(j for j,x in enumerate(h) if x)] for h in H]
    F={}
    for i in range(8):
        p=H[i]+(0,)*7
        for a,x in enumerate(axes[i]):
            co=form(H[i]+(0,),x+(0,))[1][1]
            z=exterior(vec(p),co);F[i,a]=fm(z).tocsr()
    S=[slash(unit(11,j)).tocsr() for j in range(11)];det={};checks=0;trips=0
    for i,j in combinations(range(8),2):
        rows=[[int(qmatrix([H[i],a,H[j],b]).det()) for b in axes[j]] for a in axes[i]]
        det[i,j]=np.asarray(rows,dtype=object)
    for i,j in product(range(8),repeat=2):
        if i==j:continue
        D=det[min(i,j),max(i,j)];D=D if i<j else D.T
        ref=None;pair=None
        for a,b in product(range(3),repeat=2):
            for k,Y in enumerate(S):
                Z=F[i,a]@Y@F[j,b];Z.eliminate_zeros();checks+=1
                if k!=4 or not D[a,b]:assert not Z.nnz
                elif ref is None:
                    assert Z.nnz;ref=(int(D[a,b]),Z);pair=Z
                else:
                    R=Z*ref[0]-ref[1]*int(D[a,b]);R.eliminate_zeros();assert not R.nnz
        if pair is None:continue
        for h in range(8):
            if h in (i,j):continue
            for b,Y in product(range(3),S):
                Z=pair@Y@F[h,b];Z.eliminate_zeros();assert not Z.nnz;trips+=1
    T=np.zeros((3,)*8,dtype=object)
    for f,w in zip(fs,ws):
        if w:
            z=np.array([int(w)],dtype=object)
            for q in vp.screens(f):z=np.kron(z,np.asarray(q,dtype=object))
            T+=z.reshape(T.shape)
    # Use 4 times the Bose-projected tensor to keep integral arithmetic.
    sym=T+T.swapaxes(0,1)+T.swapaxes(2,3)+T.swapaxes(0,1).swapaxes(2,3)
    raw=contract_all(T,det);symmetric=contract_all(sym,det)
    # Independently contract the four disjoint pairs directly on the 231 fixtures.
    test=0
    for pairs in matchings(list(range(8))):
        if len(pairs)!=4:continue
        U=T;labels=tuple(range(8))
        for i,j in pairs:U,labels=remove_axis(U,labels,i,j,det[i,j])
        literal=0
        for f,w in zip(fs,ws):
            if not w:continue
            q=vp.screens(f)
            val=int(w)
            for i,j in pairs:
                val*=int(np.asarray(q[i],dtype=object)@det[i,j]@np.asarray(q[j],dtype=object))
            literal+=val
        assert literal==int(U);test+=1
    print(json.dumps(dict(two_vertex_directions=checks,three_vertex_controls=trips,
        complete_matching_rechecks=test,raw=raw,twins_averaged_times_four=symmetric,seconds=perf_counter()-t,
        convention='Labels 0..7. A two-flux read is proportional to det(h_i,a_i,h_j,a_j) k^5. All runs of three vanish for any routed momenta.'),indent=2))
if __name__=='__main__':main()
