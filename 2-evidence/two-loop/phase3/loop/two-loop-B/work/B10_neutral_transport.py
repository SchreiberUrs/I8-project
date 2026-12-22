"""Entire CJS boson, Rarita and commuting-ghost first-order heat transports on the neutral A12 background."""
from collections import defaultdict
from functools import cache
from itertools import combinations,combinations_with_replacement
from pathlib import Path
from hashlib import sha256
from time import perf_counter
import sys,json
import numpy as np
from B10_contact_exact import neutral,strength,W
from flint import fmpq_mat
A=W.parents[1]/'two-loop-A/work'
sys.path.insert(0,str(A))
from A0012_boson_response import stress,cs_source,hact,trh,divergence,dual
from A0012_integer_jets import rawN
from A0012_pauli_metric_split import pmat
from A0012_actual_fp import fm,slash
from A0012_physical_kernels import M3,IX3,exterior,vec,csr_matrix

H=list(combinations_with_replacement(range(11),2))
IH={v:i for i,v in enumerate(H)}
def grade(i):
    return 1 if i<4 else -1 if 5<=i<9 else 0

def columns():
    out=[]
    for ns in list(combinations(range(4),1))+list(combinations(range(4),2)):
        h=tuple(int(i in ns) for i in range(5))
        for a in range(4):
            datum=strength(h+(0,)*5,neutral(h,a))
            if datum:out.append({sum(1<<i for i in k):v for k,v in datum.items()})
    blades=sorted(set().union(*(d.keys() for d in out)))
    mat=fmpq_mat([[d.get(k,0) for d in out] for k in blades])
    red,r=mat.rref()
    idx=[next(j for j in range(red.ncols()) if red[i,j]) for i in range(r)]
    assert r==20
    return [out[j] for j in idx]

def boson(F,w):
    # 18 times the principal first-order part of the coupled gauge-fixed
    # linearized Einstein and Maxwell-Chern-Simons equations. Strip Fourier i.
    B=np.zeros((231,231),dtype=np.int64)
    for k,(a,b) in enumerate(H):
        hh={(a,b):1,(b,a):1}
        term={i:9*trh(hh)*v for i,v in F.items()}
        for i,v in hact(hh,F).items():term[i]=term.get(i,0)-18*v
        for r,t in divergence(w,term).items():
            B[66+IX3[r],k]=int(t)
    for k,blade in enumerate(M3,66):
        K=exterior(vec(w),{blade:1})
        T=stress(F,K)
        trace=trh(T)
        for i,j in H:
            B[IH[i,j],k]=18*T.get((i,j),0)-2*int(i==dual(j))*trace
        for r,t in cs_source(F,K).items():
            B[66+IX3[r],k]=18*t
    return csr_matrix(B)

def matrices(forms,w):
    rb=rawN(w)
    g=slash(w)
    out={'boson':[],'RS':[],'FP':[]}
    for F in forms:
        for name,B in [('boson',boson(F,w)),('RS',rb@pmat(F)),('FP',g@fm(F))]:
            B.eliminate_zeros()
            out[name].append(B.tocsr())
    return out
def weights():
    spin=[2-(i&15).bit_count() for i in range(32)]
    return dict(boson=[grade(i)+grade(j) for i,j in H]+[sum(grade(i) for i in range(11) if m>>i&1) for m in M3],
           RS=[grade(i)+s for i in range(11) for s in spin],FP=spin)
def table(ops,wt):
    groups={v:[i for i,w in enumerate(wt) if w==v] for v in sorted(set(wt))}
    blocks={}
    for B in ops:
        i,j=B.nonzero()
        assert all(wt[a]==wt[b]-1 for a,b in zip(i,j)),[(a,b,wt[a],wt[b]) for a,b in zip(i,j) if wt[a]!=wt[b]-1][:8]
    for src,I in groups.items():
        dest=groups.get(src-1)
        if dest:
            raw=[B[dest,:][:,I].toarray().T for B in ops]
            blocks[src]=[fmpq_mat(w.tolist()) for w in raw if np.any(w)]
    cur={v:fmpq_mat(np.eye(len(I),dtype=np.int64).tolist()) for v,I in groups.items()}
    dims=[{v:a.nrows() for v,a in cur.items()}]
    while cur:
        new={}
        for src,J in cur.items():
            if src not in blocks:continue
            cols=len(groups[src-1]);rows=[]
            for T in blocks[src]:
                V=J*T
                rows.extend(V.entries())
            if not rows:continue
            M=fmpq_mat(len(rows)//cols,cols,rows)
            reduced,rank=M.rref()
            if rank:new[src-1]=fmpq_mat(rank,cols,reduced.entries()[:rank*cols])
        cur=new
        dims.append({v:z.nrows() for v,z in cur.items()})
    return dims

def main():
    tt=perf_counter()
    forms=columns()
    grades=weights()
    result={}
    for key,last in [('nonnull',1),('null',0)]:
        w=tuple(int(i==4)+last*int(i==9) for i in range(11))
        mats=matrices(forms,w)
        result[key]={}
        for name in ('boson','RS','FP'):
            seq=table(mats[name],grades[name])
            result[key][name]=seq
            print(key,name,[sum(t.values()) for t in seq],round(perf_counter()-tt,2),flush=True)
    dest=W/'B10-neutral-transport.json'
    inputs=[Path(__file__),W/'B10_contact_exact.py']+[A/n for n in ('A0012_boson_response.py','A0012_integer_jets.py',
         'A0012_pauli_metric_split.py','A0012_actual_fp.py','A0012_physical_kernels.py','A0013_neutral_fp.py')]
    dest.write_text(json.dumps(dict(reduced_neutral_flux_dimension=len(forms),rational_image_dimensions=result,
        convention='18 times coupled bosonic principal, unscaled spinor FP flux and raw Rarita-Pauli numerator. Common nonzero species scale does not change image dimensions.',
        inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in inputs}),indent=2)+'\n',encoding='utf-8')
    print(sha256(dest.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()
