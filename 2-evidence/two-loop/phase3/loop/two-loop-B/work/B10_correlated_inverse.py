"""Rational universal neutral image bounds with the common Fourier covector and the actual incoming first step."""
from collections import defaultdict
from hashlib import sha256
from itertools import combinations_with_replacement
from math import gcd
from pathlib import Path
from time import perf_counter
import json
from B10_neutral_inverse import W,columns,boson,ff,rawN,pmat,H,M3,np,fmpq_mat
from B10_neutral_fixture import ch,neutral,strength
from B10_canonical_fp import U,V,add
from B10_protected_span import compositions

def wtvec(a):
    return tuple(2*(int(a==j)-int(a==j+5)) for j in (1,2,3))
def grade(spec):
    vec=[wtvec(a) for a in range(11)]
    if spec=='RS':
        s=[tuple(1-2*((m>>j)&1) for j in (1,2,3)) for m in range(32)]
        return [add(a,b) for a in vec for b in s]
    return [add(vec[i],vec[j]) for i,j in H]+[add(*(vec[i] for i in range(11) if m>>i&1)) for m in M3]
def own():
    # h is quadratically present in F(h,a) and once more in h'. Twenty
    # barycentric nodes are unisolvent for homogeneous cubics in four variables.
    for h in compositions(4,3):
        hh=tuple(h)+(0,);hw=hh+(0,0,0,0,h[0],0)
        for a in range(4):
            f=strength(hh+(0,)*6,neutral(hh,a));F={sum(1<<k for k in w):v for w,v in f.items()}
            if F:yield F,hw
def produce(spec):
    F=columns();k=add(V,U);dirs=[]
    for j in range(4):
        dirs.append(tuple(int(i==j) + int(i==9 and j==0) for i in range(11)))
    def op(f,w):
        return boson(f,w) if spec=='boson' else rawN(w)@pmat(f)
    for f in F:yield 'linear',op(f,k)
    for f,w in own():
        v=op(f,w);yield 'linear',ch(v) if spec=='boson' else v
    for w in dirs:
        for f in F:yield 'shift',op(f,w)
    if spec=='boson':
        for a,c in combinations_with_replacement(F,2):yield 'quadratic',ff(a,c)
def matrix_blocks(spec):
    weights=grade(spec)
    labels=sorted(set(weights));groups=[[i for i,r in enumerate(weights) if r==k] for k in labels]
    index=np.array([labels.index(k) for k in weights],dtype=np.int64);N=len(labels)
    data={};seen=defaultdict(set);stats=defaultdict(int)
    for family,B in produce(spec):
        B=B.tocsr();B.eliminate_zeros();co=B.tocoo()
        stats[family]+=1
        for tag in np.unique(N*index[co.col]+index[co.row]):
            src,dst=divmod(int(tag),N)
            x=B[groups[dst],:][:,groups[src]].toarray().T.copy()
            v=x[x!=0];g=gcd(*(abs(int(z)) for z in v))
            x//=g*(1 if v[0]>0 else -1)
            k=(family,src,dst);sig=x.tobytes()
            if sig in seen[k]:continue
            seen[k].add(sig)
            if k not in data:data[k]=[]
            data[k].append(fmpq_mat(x.tolist()))
    return groups,data,stats
def basis(rows,k):
    if not rows:return None
    R,n=fmpq_mat(len(rows)//k,k,rows).rref()
    return fmpq_mat(n,k,R.entries()[:n*k]) if n else None
def solve(spec):
    gr,ops,stats=matrix_blocks(spec)
    spaces=[{i:fmpq_mat(np.eye(len(g),dtype=np.int64).tolist()) for i,g in enumerate(gr)}]
    simple=[sum(map(len,gr))];hist=[]
    for n in range(1,8):
        by=defaultdict(list)
        for (family,src,dst),L in ops.items():
            if family=='shift' and n==1:continue
            h=2 if family=='quadratic' else 1
            if n<h or src not in spaces[n-h]:continue
            old=spaces[n-h][src]
            for v in L:by[dst].extend((old*v).entries())
        nxt={}
        for j,c in by.items():
            v=basis(c,len(gr[j]))
            if v is not None:nxt[j]=v
        simple.append(sum(v.nrows() for v in nxt.values()));spaces.append(nxt)
        hist.append([v.nrows() if v is not None else 0 for v in (nxt.get(i) for i in range(len(gr)))])
        if not simple[-1] and (spec=='RS' or not simple[-2]):break
    return dict(layers=simple,by_weight=hist,operators=dict(stats),blocks=sum(map(len,ops.values())))
def main():
    start=perf_counter();res={}
    for sp in ('RS','boson'):
        res[sp]=solve(sp);print(sp,res[sp]['layers'],res[sp]['blocks'],round(perf_counter()-start,1),flush=True)
    dst=W/'B10-correlated-inverse.json';src=(Path(__file__),W/'B10-neutral-inverse.json',W/'B10_neutral_fixture.py',W/'B10_protected_span.py')
    dst.write_text(json.dumps(dict(common_covector='ell(h)=h[0], k=v+u, hprime=h+h[0]u',results=res,
      inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in src}),indent=2)+'\n',encoding='utf-8')
    print(sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()

