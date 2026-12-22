"""Polarized four-span coefficient matrices of every released homogeneous high correction."""
from functools import cache
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product, permutations
from pathlib import Path
import argparse
import json
import sys
import numpy as np

W = Path(__file__).resolve().parent
PROJ = W.parents[2]
CHI = PROJ / 'work/two-loop/chi9-seven'
SOURCE = CHI / 'work/source'
ARC = PROJ / 'vendor/Codex/2026-11-08/continue-the-i8-deformation-proof-project/work'
sys.path.insert(0,str(SOURCE))
from seven_gram_crossed_cartan import crossed_indices
from seven_gram_internal_bridges import positions
from seven_gram_symmetric_cartan import perm_indices
from seven_fiveplane_boundary import emap,tmap,es,ts,K
from seven_gram_two_triples import TYPES

SLOTS = tuple(combinations_with_replacement(range(6),2))
PAIRS = tuple(combinations(range(6),2))
PM = np.array(list(permutations(range(7))))
O = np.asarray(K.J4,dtype=np.int64)
PERM = perm_indices()

def digest(path):
    return sha256(path.read_bytes()).hexdigest()

def inverse(z,p):
    n=len(z)
    aug=np.column_stack((z,np.eye(n,dtype=np.int64)))%p
    for k in range(n):
        j=next(j for j in range(k,n) if aug[j,k])
        aug[[k,j]]=aug[[j,k]]
        aug[k]=aug[k]*pow(int(aug[k,k]),-1,p)%p
        v=aug[:,k].copy();v[k]=0
        aug=(aug-v[:,None]*aug[k])%p
    return aug[:,n:]

def frame(seed,p):
    # Integral lift of exactly the same rank-four points as B5 for modulus 1009.
    rng=np.random.default_rng(seed)
    while True:
        z=rng.integers(0,1009,(7,7),dtype=np.int64)
        try: inverse(z,1009);break
        except StopIteration:pass
    z=(z+504)%1009-504
    y=inverse(z,p).T
    Z=np.zeros((14,14),dtype=np.int64)
    Z[:7,::2]=z%p;Z[7:,1::2]=y
    return Z[[0,1,13,12]],Z[[2,3,4,9,10,11]],z

@cache
def exterior_indices(h):
    cols=np.array(list(combinations(range(14),h)))
    bits=1<<cols
    masks=bits.sum(axis=1)
    return cols,masks,masks[:,None]^bits

def exterior(rows,p):
    prev=np.zeros(1<<14,dtype=np.int64);prev[0]=1
    for h,row in enumerate(rows,1):
        cols,masks,sub=exterior_indices(h)
        out=np.zeros_like(prev)
        out[masks]=((prev[sub]*row[cols])@np.array([(-1)**i for i in range(h-1,-1,-1)]))%p
        prev=out
    return prev

def qlabel(j):
    return 1 if j<3 else -1

def charge(slots):
    return np.array([sum(qlabel(j) for j in pair) for pair in slots])

def closed_masks(group):
    return np.array([sum(3<<(2*j) for j in a) for a in group])

def masses(l,p):
    return exterior(l,p)[closed_masks(es)][emap].astype(np.int64)

def sym_tensor(l,lab,p):
    m=np.array([exterior([*l,row],p) for row in lab])
    out=np.zeros((len(SLOTS),5040,4,4),dtype=np.int64)
    half=pow(2,-1,p)
    for s,t,u in product(range(2),repeat=3):
        ix,jx,sign,x,y=positions(s,t,u,4,5)
        left=l[:,x].T;right=l[:,y].T
        T=left[:,:,None]*right[:,None,:]%p
        for i,(a,b) in enumerate(SLOTS):
            d=(m[a,ix]*m[b,jx]+m[b,ix]*m[a,jx])%p*half%p
            out[i]+=(d*sign%p)[:,None,None]*T%p
    return out%p

def alt_data(l,lab,p):
    Ms=np.array([exterior([*l,lab[a],lab[b]],p) for a,b in PAIRS])
    triple=Ms[:,closed_masks(ts)][:,tmap]
    mat=l.T@O@l%p
    cross=np.zeros((3,len(PAIRS),5040),dtype=np.int64)
    A=np.zeros((len(PAIRS),5040,4,4),dtype=np.int64)
    for mask,sign,j,k in crossed_indices():
        d=Ms[:,mask]*sign%p
        U=l[:,j].T[:,:,None]*l[:,k].T[:,None,:]%p
        A+=d[:,:,None,None]*U[None,:,:,:]%p
        for i,b in enumerate((0,2,4)):
            D=2*PM[:,b]
            r=(mat[j,D]*mat[k,D+1]-mat[j,D+1]*mat[k,D])%p
            cross[i]+=d*r
    return A%p,triple,cross%p

def lorentz_pair(A,seq,p):
    n=len(A)
    dual=(O@A@O.T)%p
    L=A.transpose(1,0,2,3).reshape(5040,n,16)
    R=dual[:,PERM(seq)].transpose(1,2,3,0).reshape(5040,16,n)
    return (L@R)%p

def scalar_pair(L,R,p):
    return L.T[:,:,None]*R.T[:,None,:]%p

def accumulate(matrix,ma,edges,p):
    w=np.ones(len(ma),dtype=np.int64)
    for j in edges:w=w*ma[:,j]%p
    return (w@matrix.reshape(len(w),-1)%p).reshape(matrix.shape[1:])

def selection(OA,rows):
    # Count wrong entries directly, with both off-diagonal Lorentz slots kept.
    spin=np.array([1,1,-1,-1]);q=charge(rows)
    bad=q[:,None,None]+spin[None,:,None]+spin[None,None,:]!=0
    return int(np.count_nonzero(OA.transpose(0,2,3,1)[bad]))

def released(kind):
    return json.loads((CHI/(kind+'-CONTACT-BLOCK.json')).read_bytes())

def solve(seed,p):
    l,lab,z=frame(seed,p)
    ma=masses(l,p)
    A=sym_tensor(l,lab,p)
    assert selection(A,SLOTS)==0
    full,previous=[],None
    for e,f,seq,edges in released('SYMMETRIC')['patterns']:
        assert (e,f)==(4,5)
        if seq!=previous:
            V=lorentz_pair(A,seq,p);previous=seq
        c=accumulate(V,ma,edges,p)
        full.append((c+c.T)%p)
    del A,V
    A,T,C=alt_data(l,lab,p)
    assert selection(A,PAIRS)==0
    alt=[];previous=None;half=pow(2,-1,p)
    for kind,pat in released('ALTERNATING')['recipes']:
        if kind=='triples':
            typ,edges=pat;a,b=TYPES[typ];key=(kind,typ)
            if key!=previous:V=scalar_pair(T[:,:,a],T[:,:,b],p)
        elif kind=='cross':
            a,b,edges=pat;key=(kind,a,b)
            if key!=previous:V=scalar_pair(C[a],T[:,:,b],p)
        elif kind=='double':
            a,b,seq,edges=pat;key=(kind,a,b,tuple(seq))
            if key!=previous:V=scalar_pair(C[a],C[b][:,PERM(seq)],p)
        else:
            assert kind=='bridge'
            seq,edges=pat;key=(kind,tuple(seq))
            if key!=previous:V=lorentz_pair(A,seq,p)
        previous=key;c=accumulate(V,ma,edges,p)
        alt.append((c+c.T)%p*half%p)
    vals=[]
    for edges in released('SCALAR')['patterns']:
        w=np.ones(5040,dtype=np.int64)
        for e in edges:w=w*ma[:,es.index(tuple(e))]%p
        vals.append([[int(w.sum()%p)]])
    arrays=[np.array(x,dtype=np.int64) for x in (full,alt,vals)]
    qs=[charge(SLOTS),charge(PAIRS),np.zeros(1,dtype=int)]
    result={}
    for kind,v,q in zip(('symmetric','alternating','scalar'),arrays,qs):
        wrong=v[:,q[:,None]!=q[None,:]]
        assert not np.any(wrong)
        result[kind]=dict(columns=len(v),nonzero_coefficients=np.count_nonzero(v,axis=(1,2)).tolist(),
          unequal_charge_nonzero=np.count_nonzero(wrong,axis=1).tolist(),
          nonzero_by_equal_charge={str(c):int(np.count_nonzero(v[:,q==c][:,:,q==c])) for c in sorted(set(q))})
    archive=W/f'B11-high-labels-{seed}-{p}.npz'
    np.savez_compressed(archive,symmetric=arrays[0],alternating=arrays[1],scalar=arrays[2],z=z)
    src=[Path(__file__),*(CHI/(k+'-CONTACT-BLOCK.json') for k in ('SYMMETRIC','ALTERNATING','SCALAR')),
         SOURCE/'seven_gram_crossed_cartan.py',SOURCE/'seven_gram_internal_bridges.py',
         SOURCE/'seven_gram_symmetric_cartan.py',SOURCE/'seven_gram_two_triples.py',
         CHI/'REBUILD-SYMMETRIC-CONTACTS.py',CHI/'REBUILD-ALTERNATING-CONTACTS.py',CHI/'REBUILD-SCALAR-CONTACTS.py']
    dst=W/f'B11-contacts-{seed}-{p}.json'
    dst.write_text(json.dumps(dict(seed=seed,prime=p,results=result,open_slot_charge_exceptions=[0,0],
        matrices=archive.name,matrix_sha256=digest(archive),inputs={f.name:digest(f) for f in src}),indent=2)+'\n',encoding='utf-8')
    print(seed,p,[(k,len(v['nonzero_coefficients']),v['nonzero_by_equal_charge']) for k,v in result.items()],digest(dst),flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--seed',type=int,default=89801);ap.add_argument('--prime',type=int,default=1009)
    opts=ap.parse_args();solve(opts.seed,opts.prime)

