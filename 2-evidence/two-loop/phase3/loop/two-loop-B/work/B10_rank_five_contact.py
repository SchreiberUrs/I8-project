"""Polarized determinant contact supported on momenta of rank at least five, tested on the A12 upper."""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations,combinations_with_replacement,product
from pathlib import Path
from time import perf_counter
from zipfile import ZipFile
import json
import numpy as np
from B10_normal_trace import W,fmpq_mat,fmpq
import B10_adapted_contact as b

def geometry():
    with ZipFile(b.PACK) as z:hs=json.loads(z.read('d9-ordinary-cut-coverage.json'))['geometries'][0]['center']
    w=list(map(Q,('-5/22','3/11','-5/22','3/11','0')))
    vec=[v+[0]*5 for v in hs[:8]]+[hs[8]+w,hs[9]+[-x for x in w]]
    mat=lambda vs:fmpq_mat([[fmpq(str(t)) for t in v] for v in vs])
    I=[]
    for j in range(10):
        if mat([vec[i] for i in I+[j]]).rank()>len(I):I.append(j)
    B=mat([vec[i] for i in I]);rr,k=B.rref()
    assert k==5
    J=[next(i for i in range(10) if rr[j,i]) for j in range(5)]
    X=mat([[v[i] for i in J] for v in vec])*mat([[vec[j][i] for i in J] for j in I]).inv()
    assert X*B==mat(vec)
    vol=Q(str((X.transpose()*X).det()))
    minors=sum(Q(str(fmpq_mat([[X[j,i] for i in range(5)] for j in S]).det()))**2 for S in combinations(range(10),5))
    assert minors==vol and vol
    return I,vol

def det_batch(v,inv,p):
    n=v.shape[0];ans=np.ones(n,dtype=np.int64)
    for k in range(5):
        for i in range(k+1,5):
            s=(v[:,k,k]==0)&(v[:,i,k]!=0)
            if s.any():
                tmp=v[s,k,:].copy();v[s,k,:]=v[s,i,:];v[s,i,:]=tmp;ans[s]=-ans[s]
        pivot=v[:,k,k].copy()
        ans=ans*pivot%p
        if k<4:
            w=v[:,k+1:,k]*inv[pivot,None]%p
            v[:,k+1:,k+1:]=(v[:,k+1:,k+1:]-w[:,:,None]*v[:,None,k,k+1:])%p
    return ans

def prepare(I,p):
    b.P=p
    mom,n,e,wt,waves,pol=b.data()
    forms=[[b.dense([b.interior(mom[i],b.interior(n,f)) for f in fs],2) for fs in waves] for i in I]
    def observe(i,j,A):
        return ((pol[i]@A%p)*pol[j]).sum(axis=1)%p
    qs=list(combinations_with_replacement(range(5),2))
    labs=list(combinations(range(10),2))
    cells=np.empty((len(labs),len(qs),len(wt)),dtype=np.int64)
    for k,(i,j) in enumerate(labs):
        for l,(v,w) in enumerate(qs):
            gram=(b.pair(forms[v][i],forms[w][j],2)+b.pair(forms[w][i],forms[v][j],2))%p
            cells[k,l]=observe(i,j,gram)
    return cells,wt,qs,labs

def solve(p,I,vol):
    A,wt,qs,labs=prepare(I,p)
    signs=np.asarray([(1,)+v for v in product((-1,1),repeat=9)],dtype=np.int64)
    cof=signs.prod(axis=1)
    two=np.asarray([signs[:,i]*signs[:,j] for i,j in labs],dtype=np.int64).T
    inv=np.array([0]+[pow(i,-1,p) for i in range(1,p)],dtype=np.int64)
    z=np.zeros(len(wt),dtype=np.int64)
    for i in range(0,len(signs),16):
        blocks=(two[i:i+16]@A.reshape(45,-1)%p).reshape(16,15,-1)
        vals=np.empty((16,len(wt),5,5),dtype=np.int64)
        for j,(a,c) in enumerate(qs):
            vals[:,:,a,c]=vals[:,:,c,a]=blocks[:,j,:]
        det=det_batch(vals.reshape(-1,5,5),inv,p).reshape(16,-1)
        z=(z+cof[i:i+16]@det)%p
    norm=vol.numerator*pow(vol.denominator,-1,p)%p*pow((-2)**5*512,-1,p)%p
    z=z*norm%p
    return dict(raw=int(wt@z)%p,nonzero_products=int(np.count_nonzero(z)),fixture_values=z.tolist())

def main():
    t=perf_counter();I,vol=geometry();out={}
    for p in (1009,1013,65537):
        out[p]=solve(p,I,vol)
        print(p,out[p]['raw'],out[p]['nonzero_products'],round(perf_counter()-t,2),flush=True)
    dest=W/'B10-rank-five-contact.json';src=(Path(__file__),W/'B10_adapted_contact.py',b.PACK,b.SEP,b.D2,b.A/'A0012-onepoint-contact.json')
    dest.write_text(json.dumps(dict(momentum_basis=I,five_volume_square_sum=str(vol),rule='all five-momentum minors squared paired through the quadratic normal-flux form',
      results=out,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in src}),separators=(',',':'))+'\n',encoding='utf-8')
    print(sha256(dest.read_bytes()).hexdigest())
if __name__=='__main__':
    main()

