"""Transport product determinants to the interleaved exterior basis, test the PBW pairing, and retain both conventions."""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from pathlib import Path
import json
import B11_hook_exact as X
from B11_fibre import mod,weight,masks_for
W=X.W
def faces(m):
    return (tuple(i for i in range(6) if m>>(2*i)&1),tuple(i for i in range(6) if m>>(2*i+1)&1))
def shuffle(m):
    a,b=faces(m);return (-1)**sum(i>j for i in a for j in b)
def lower_faces(vec,r):
    out={}
    for pair,c in vec.items():
        for t,face in enumerate(pair):
            for a,b,s in X.LABEL_ROOTS[r]:
                if b not in face or a in face:continue
                u=[a if h==b else h for h in face]
                sign=(-1)**sum(x>y for i,x in enumerate(u) for y in u[i+1:])
                v=list(pair);v[t]=tuple(sorted(u));X.add(out,tuple(v),c*sign*s)
    return out
def words_test():
    ms,bs,A=X.labels()
    # Check the product-of-determinants lowering before any Fock projection.
    queue=[{23:1}];piv={};check=0
    for v in queue:
        if not v:continue
        wt=X.wt(next(iter(v)))
        if not X.append_basis(piv.setdefault(wt,{}),v):continue
        d={faces(m):c*shuffle(m) for m,c in v.items()}
        for j in range(3):
            z=X.lower(v,j);p=lower_faces(d,j);assert {faces(m):c*shuffle(m) for m,c in z.items()}==p
            queue.append(z);check+=1
    return check
def corrected_kinematic(label=0):
    loc=W/f'B11-physical-hook-kinematic-{label}.json'
    if loc.is_file():
        d=json.loads(loc.read_bytes());return X.qt(d['C']),d['meta']
    old=X.labels
    ms,bs,A=old()
    T=X.fmpq_mat(len(ms),len(ms))
    for i,m in enumerate(ms):T[i,i]=shuffle(m)
    try:
        X.labels=lambda:(ms,bs,A*T)
        C,meta=X.kinematic(89801,label)
    finally:X.labels=old
    loc.write_text(json.dumps(dict(meta=meta,C=[[str(C[i,j]) for j in range(C.ncols())] for i in range(C.nrows())],
        inputs={f.name:X.digest(f) for f in (Path(__file__),W/'B11_hook_exact.py',W/'B5-raw-six-211.json')}),separators=(',',':'))+'\n',encoding='utf-8')
    return C,meta
def make(C,d):
    old=X.load_or_build
    try:
        X.load_or_build=lambda *a:(C,d)
        return X.Hook()
    finally:X.load_or_build=old
WEIGHTS=((4,4,0,0),(5,5,1,1),(6,6,0,0),(3,3,1,1),(4,4,2,2))
def compute():
    checks=words_test()
    hook=make(*corrected_kinematic())
    picked=(3342387,15926067,11739447);read=sum(c*hook.value(m) for m,c in zip(picked,(-4,3,-7)))
    out={}
    for j,occ in enumerate(WEIGHTS):
        ms=[m for m in masks_for(occ) if (sum(weight(m))==0 if j<3 else weight(m)==(2,0,-2))]
        v={str(m):str(a) for m in ms if (a:=hook.value(m))}
        out[str(occ)]=dict(eligible=len(ms),nonzero=len(v),values=v)
    dest=W/'B11-physical-hook.json';inputs=[Path(__file__),W/'B11_hook_exact.py',W/'B11_fibre.py',W/'B11-physical-hook-kinematic-0.json']
    dest.write_text(json.dumps(dict(exact_components=out,lowering_checks=checks,mask_shuffle_minus=sum(shuffle(m)<0 for m in X.labels()[0]),
      witness_masks=picked,values=[str(hook.value(m)) for m in picked],functional=str(read),
      residues={str(p):mod(read,p) for p in (1009,1013,65537)},inputs={f.name:X.digest(f) for f in inputs}),separators=(',',':'))+'\n',encoding='utf-8')
    print(checks,mod(read,1009),X.digest(dest),flush=True)
if __name__=='__main__':compute()

