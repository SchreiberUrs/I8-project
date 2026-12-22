"""Transpose both k=1-low joint scalars through the ordinary four-leg Ward variation."""
from B6_unit_3321 import get
from B6_homotopy import beta
from A0010_3210_row import expansions,sgn
from A0010_3210_transpose import unpack,combine,controls
from functools import cache
from collections import Counter
import numpy as np,json,hashlib
from pathlib import Path
SCALE=840
@cache
def specs(low,high,f):
    a=[]
    for (new,*hi),ns,sg in expansions(high,0):
        if low&new:continue
        occ=(low|new,*hi)
        sg*=sgn(low,new)*(-1)**sum((3+j+f)*v.bit_count() for j,v in enumerate(occ))
        a.append((sum((1,0,3,2)[v]<<(2*j) for j,v in enumerate(occ)),sg,*ns))
    return np.array(a,dtype=np.int64).T
def encode_seed(k,v):
    fs=[[(k>>(8*j+2*f))&3 for j in range(4)] for f in range(4)]
    v*=(-1)**sum(fs[f][j].bit_count()*fs[g][m].bit_count() for j in range(4) for m in range(j+1,4) for f in range(4) for g in range(f))
    pair=[specs(f[0],sum(x<<(2*j) for j,x in enumerate(f[1:])),p) for p,f in enumerate(fs)]
    key=0;wt=v;ns=[0]*3
    for f,a in enumerate(pair):
        shape=[1]*4;shape[f]=a.shape[1];r=[x.reshape(shape) for x in a]
        key=key+(r[0]<<(8*f));wt=wt*r[1];ns=[x+y for x,y in zip(ns,r[2:])]
    return key,wt,ns
def combine_chunks(chunks):
    if not chunks:return {}
    keys=np.concatenate([k for k,v in chunks]);vs=np.concatenate([v for k,v in chunks])
    ix=np.argsort(keys);keys=keys[ix];vs=vs[ix];kk,idx=np.unique(keys,return_index=True)
    return {int(k):int(v) for k,v in zip(kk,np.add.reduceat(vs,idx)) if v}
def row(z):
    # In a selected q_i ghost coefficient, the incoming low occupancy is h+1
    # for a low charge and h for a high charge. Thus h=1 is a genuine open edge.
    out=[[] for _ in range(6)];caps=(2,2,4)
    for k,v in z.items():
        controls();key,wt,ns=encode_seed(k,v)
        n=(k&255).bit_count();h=n+sum(ns)
        d=[8-((k>>(8*(j+1)))&255).bit_count()+ns[j] for j in range(3)]
        ok=[x<=y for x,y in zip(d,caps)];allok=ok[0]&ok[1]&ok[2]
        W=np.array([int(SCALE*beta(i,n)) if i>n else 0 for i in range(9)])
        def record(j,cond,scale):
            if np.any(cond):out[j].append((key[cond],(wt*scale)[cond]))
        record(0,(h==1)&allok,(8-h)*W[2])
        if n==2:record(1,(h==2)&allok,SCALE)
        for j in range(3):
            cond=(d[j]==caps[j]+1)&(h>=2)&(ns[j]>0)&ok[(j+1)%3]&ok[(j+2)%3]
            record(j+2,cond,-ns[j]*W[h])
        record(5,(h==8)&allok,-SCALE)
    return [combine_chunks(x) for x in out]
def build(outdir=None):
    result=[]
    for i,z in enumerate(get()):
        rows=row(z);receipt=[]
        for j,r in enumerate(rows):
            a=np.array(sorted(r.items()),dtype=np.int64).reshape(-1,2)
            if outdir:np.save(outdir/f'B6-3321-r{i}-c{j}.npy',a,allow_pickle=False)
            receipt.append(dict(count=len(r),l2=sum(v*v for v in r.values()),sha256_integer_pairs=hashlib.sha256(a.astype('<i8').tobytes()).hexdigest()))
        result.append(receipt)
    return dict(denominator=SCALE,channels=['low k1 spinor','low k1 missing spin2','first k3 spinor','second k3 spinor','k2 spinor','h=8 norm'],rows=result)
if __name__=='__main__':
    p=Path(__file__).parent
    rec=build(p);(p/'B6-3321-ordinary.json').write_text(json.dumps(rec,indent=2)+'\n');print(json.dumps(rec))

