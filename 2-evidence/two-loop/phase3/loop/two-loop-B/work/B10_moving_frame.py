"""Use a distinct null-rotation frame at each subset momentum to bound the true neutral inverse."""
from collections import defaultdict
from functools import cache
from hashlib import sha256
from itertools import combinations_with_replacement
from math import gcd
from pathlib import Path
from time import perf_counter
import json
from B10_neutral_inverse import W,columns,boson,ff,rawN,pmat,H,M3,np,fmpq_mat
from B10_neutral_fixture import ch,neutral,strength
from B10_canonical_physical import tensor_frame
from B10_canonical_fp import U,V,add
from B10_protected_span import compositions

def weights(spec):
    ve=[tuple(2*(int(a==j)-int(a==j+5)) for j in range(5)) for a in range(11)]
    if spec=='RS':
        sp=[tuple(1-2*((m>>j)&1) for j in range(5)) for m in range(32)]
        return [add(a,b) for a in ve for b in sp]
    return [add(ve[a],ve[b]) for a,b in H]+[add(*(ve[i] for i in range(11) if m>>i&1)) for m in M3]
@cache
def frames(h):return tensor_frame(add(V,h))[:2]
def operators(spec):
    Nv=rawN(V);Nu=rawN(U)
    # All h-grid sites of total degree <=5 are unisolvent on the nonhomogeneous
    # generator polynomial. The rank-two vector transvection has no third
    # exterior power, so T on form and symmetric tensors has degree at most two.
    degree=4 if spec=='RS' else 5
    for layer in range(1,degree+1):
        for t in compositions(4,layer):
            h=t+(0,)*7;hh=add(h,tuple(t[0]*k for k in U));T=frames(h)[int(spec=='RS')]
            for a in range(4):
                fs=strength(h,neutral(t+(0,),a))
                F={sum(1<<j for j in k):x for k,x in fs.items()}
                if not F:continue
                if spec=='RS':
                    P=pmat(F)
                    yield 'one',Nv@P@T
                    yield 'one',Nu@P@T
                else:
                    shift=boson(F,hh)
                    yield 'one',(boson(F,V)-shift+ch(shift))@T
                    yield 'one',boson(F,U)@T
    if spec=='boson':
        A=columns()
        for f,g in combinations_with_replacement(A,2):yield 'two',ff(f,g)
        # Independent image enlargement: after FF allow an arbitrary K screen
        # transvection instead of just the sum of the two consumed h's.
        for layer in range(3):
            for t in compositions(4,layer):
                yield 'rotate',frames(t+(0,)*7)[0]

def reduce_block(value,base):
    s=[int(x) for x in value];i=0
    while i<len(s):
        if not s[i]:i+=1;continue
        if i not in base:
            g=gcd(*s)*(1 if s[i]>0 else -1);base[i]=tuple(v//g for v in s);return
        w=base[i];a=w[i];b=s[i];g=gcd(a,b)
        s=[x*(a//g)-y*(b//g) for x,y in zip(s,w)]
        common=gcd(*s)
        if common>1:s=[x//common for x in s]
        i+=1
def blocks(spec):
    wt=weights(spec);labels=sorted(set(wt));gr=[[i for i,v in enumerate(wt) if v==j] for j in labels]
    group=np.array([labels.index(w) for w in wt],dtype=np.int64)
    loc=np.zeros(len(wt),dtype=np.int64)
    for G in gr:
        for j,k in enumerate(G):loc[k]=j
    N=len(gr);seen=defaultdict(set);table=defaultdict(dict);stats=defaultdict(int)
    for family,B in operators(spec):
        co=B.tocoo();live=co.data!=0
        ri=co.row[live];ci=co.col[live];vals=co.data[live]
        if not len(ri):continue
        tags=N*group[ci]+group[ri];srt=np.argsort(tags);tag=tags[srt]
        edge=np.concatenate(([0],np.flatnonzero(tag[1:]!=tag[:-1])+1,[len(tag)]))
        stats[family]+=1
        for lo,hi in zip(edge[:-1],edge[1:]):
            src,dst=divmod(int(tag[lo]),N);m=len(gr[src]);n=len(gr[dst]);k=(family,src,dst)
            if len(table[k])==n*m:continue
            idx=srt[lo:hi];x=np.zeros(m*n,dtype=np.int64);x[n*loc[ci[idx]]+loc[ri[idx]]]=vals[idx]
            g=int(np.gcd.reduce(x));sg=1 if x[np.flatnonzero(x)[0]]>0 else -1
            x//=g*sg;s=x.tobytes()
            if s in seen[k]:continue
            seen[k].add(s);reduce_block(x,table[k])
    data={k:[fmpq_mat(len(gr[k[1]]),len(gr[k[2]]),list(x)) for x in vs.values()] for k,vs in table.items() if vs}
    return labels,gr,data,stats

def image(family,old,ops,gr):
    by=defaultdict(list)
    for (kind,j,k),L in ops.items():
        if kind==family and j in old:
            for b in L:by[k].extend((old[j]*b).entries())
    return by
def span(by,gr):
    out={}
    for k,items in by.items():
        n=len(gr[k]);R,r=fmpq_mat(len(items)//n,n,items).rref()
        if r:out[k]=fmpq_mat(r,n,R.entries()[:r*n])
    return out
def solve(spec):
    labels,gr,ops,stats=blocks(spec)
    S=[{j:fmpq_mat(np.eye(len(v),dtype=np.int64).tolist()) for j,v in enumerate(gr)}]
    counts=[sum(map(len,gr))];last={}
    for n in range(1,8):
        raw=image('one',S[n-1],ops,gr)
        if n>=2 and spec=='boson':
            mid=span(image('two',S[n-2],ops,gr),gr)
            ext=image('rotate',mid,ops,gr)
            for k,z in ext.items():raw[k].extend(z)
        cur=span(raw,gr);S.append(cur);counts.append(sum(x.nrows() for x in cur.values()))
        if cur:last={str(labels[j]):v.nrows() for j,v in cur.items()}
        if not counts[-1] and (spec=='RS' or not counts[-2]):break
    return dict(layers=counts,last_positive_image=last,generator_count=dict(stats),linear_block_basis_count=sum(map(len,ops.values())))
def main():
    tick=perf_counter();out={}
    for sp in ('RS','boson'):
        out[sp]=solve(sp);print(sp,out[sp]['layers'],out[sp]['linear_block_basis_count'],round(perf_counter()-tick,1),flush=True)
    dst=W/'B10-moving-frame.json';src=(Path(__file__),W/'B10-correlated-inverse.json',W/'B10_canonical_physical.py',W/'B10-neutral-inverse.json')
    dst.write_text(json.dumps(dict(results=out,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in src}),indent=2)+'\n',encoding='utf-8')
    print(sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()

