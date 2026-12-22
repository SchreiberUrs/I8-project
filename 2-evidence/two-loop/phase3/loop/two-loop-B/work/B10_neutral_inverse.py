"""Certify finite degree of the entire neutral-background inverse without proper-time expansions."""
from collections import defaultdict
from itertools import combinations_with_replacement
from functools import cache
from math import gcd
from time import perf_counter
from pathlib import Path
from hashlib import sha256
import sys,json
from B10_neutral_transport import (W,A,H,IH,M3,grade,weights,columns,boson,rawN,pmat,slash,fm,csr_matrix,dual,np,fmpq_mat)
from A0012_boson_response import hs_source,trh

def fifth(i):
    return 2*(int(i==4)-int(i==9))

def bidegrees():
    fspin=[1-2*((i>>4)&1) for i in range(32)]
    f=dict(boson=[fifth(i)+fifth(j) for i,j in H]+[sum(fifth(i) for i in range(11) if m>>i&1) for m in M3],
           RS=[fifth(i)+s for i in range(11) for s in fspin],FP=fspin)
    return {k:list(zip(v,f[k])) for k,v in weights().items()}

def ff(F,G):
    # Nine times the trace-reversed mixed metric derivative of the cross stress.
    B=np.zeros((231,231),dtype=np.int64)
    for k,(a,b) in enumerate(H):
        T=hs_source({(a,b):1,(b,a):1},F,G)
        trace=trh(T)
        for i,j in H:
            B[IH[i,j],k]=9*T.get((i,j),0)-int(i==dual(j))*trace
    return csr_matrix(B)

def gen(forms,species):
    unit=lambda i:tuple(int(i==j) for j in range(11))
    pa=[pmat(F) for F in forms] if species=='RS' else []
    fs=[fm(F) for F in forms] if species=='FP' else []
    for e in (0,1,2,3,4,9):
        w=unit(e)
        if species=='RS':
            k=rawN(w);ops=[k@v for v in pa]
        elif species=='FP':
            k=slash(w);ops=[k@v for v in fs]
        else:ops=[boson(F,w) for F in forms]
        change=(grade(e)-1,fifth(e)-2)
        for x in ops:
            x.eliminate_zeros()
            yield 1,change,x
            if species=='boson' and e!=4:
                # The outgoing rather than incoming derivative of Maxwell includes
                # the neutral leg momentum. Permit its independent h -> C block.
                q=x.tocoo()
                z=(q.row>=66)&(q.col<66)
                yield 1,change,csr_matrix((q.data[z],(q.row[z],q.col[z])),shape=x.shape)
    if species=='boson':
        for i,j in combinations_with_replacement(range(len(forms)),2):
            yield 2,(-2,-4),ff(forms[i],forms[j])

def lower(a,b):
    return (a[0]+b[0],a[1]+b[1])

def rational_basis(v,rows,cols):
    if not v:return None
    a=fmpq_mat(rows,cols,v)
    r,t=a.rref()
    return fmpq_mat(t,cols,r.entries()[:t*cols]) if t else None

def blocks(forms,species):
    wt=bidegrees()[species]
    groups={v:[i for i,w in enumerate(wt) if w==v] for v in sorted(set(wt))}
    dd=defaultdict(list)
    seen=defaultdict(set)
    ops=0
    for h,ch,B in gen(forms,species):
        ops+=1
        co=B.tocoo()
        if not co.nnz:continue
        assert all(wt[i]==lower(wt[j],ch) for i,j in zip(co.row,co.col)),(species,h,ch)
        active={wt[j] for j in co.col}
        for src in active:
            dst=lower(src,ch)
            raw=B[groups[dst],:][:,groups[src]].toarray().T
            # Primitive integer matrices up to a nonzero scalar have the same
            # image. Keep one representative of each from each homogeneous block.
            c=gcd(*(abs(int(x)) for x in raw[raw!=0]))
            raw=raw//c
            if raw[raw!=0][0]<0:raw=-raw
            tag=(h,src,dst)
            u=raw.tobytes()
            if u not in seen[tag]:
                seen[tag].add(u);dd[tag].append(fmpq_mat(raw.tolist()))
    return groups,dd,ops

def run(forms,species):
    groups,dd,n=blocks(forms,species)
    I={v:fmpq_mat(np.eye(len(ids),dtype=np.int64).tolist()) for v,ids in groups.items()}
    history=[I]
    dims=[sum(v.nrows() for v in I.values())]
    flags=[]
    for m in range(1,10):
        raw=defaultdict(list)
        for (h,s,d),ops in dd.items():
            if m<h or s not in history[m-h]:continue
            basis=history[m-h][s]
            for B in ops:
                Z=basis*B
                raw[d].extend(Z.entries())
        new={}
        for d,vals in raw.items():
            c=len(groups[d]);V=rational_basis(vals,len(vals)//c,c)
            if V is not None:new[d]=V
        history.append(new)
        dims.append(sum(v.nrows() for v in new.values()))
        flags.append({str(d):v.nrows() for d,v in new.items()})
        if dims[-1]==0 and (species!='boson' or dims[-2]==0):break
    assert dims[-1]==0
    return dict(input_operator_count=n,distinct_nonzero_blocks=sum(map(len,dd.values())),dimensions=dims,by_weight=flags)

def main():
    t=perf_counter();forms=columns()
    out={}
    for name in ('FP','RS','boson'):
        out[name]=run(forms,name)
        print(name,out[name]['dimensions'],round(perf_counter()-t,2),flush=True)
    inputs=(Path(__file__),W/'B10_neutral_transport.py',W/'B10-neutral-transport.json',A/'A0012_boson_response.py')
    dst=W/'B10-neutral-inverse.json'
    dst.write_text(json.dumps(dict(image_bounds=out,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in inputs}),
        indent=2)+'\n',encoding='utf-8')
    print(sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()
