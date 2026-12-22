"""Balanced single-hard-leg Taylor order on the 96 one-origin hook sections."""
from B6_one_origin_corners import W,json,np,sha256
from B5_soft_hook_sections import Hook,frames4
from B5_soft_tate_weights import nmod_mat
from flint import fmpz_mat
from hashlib import sha256
from pathlib import Path
from fractions import Fraction
import sys
P=1009

def moment_samples(f,ws,start,number):
    pair,tri,quad=np.array([u for u,v,w in ws]),np.array([v for u,v,w in ws]),np.array([w for u,v,w in ws])
    out=[]
    for s in range(start,start+number):
        gen=np.random.default_rng(191311+s)
        # Balanced split in the longitudinal and both auxiliary rows; the
        # transverse direction is arbitrary and conserves all four row sums.
        a=np.zeros((2,4,6),np.int64);a[0,:,:5]=5*frames4(5,1,67890+s)[0]
        direction=gen.integers(0,P,4);a[1,:,:5]=-direction[:,None];a[1,:,5]=5*direction
        tables=f.raw(np.array([a[0],(a[0]+a[1])%P])%P)
        z=[tt.copy() for tt in tables]
        for t in z:t[:,:,1]=(t[:,:,1]-t[:,:,0])%P
        for t in z:t[:]=t%P
        # A rank-one shift changes any minor affinely; the next three
        # coefficients of a product only use these two terms.
        co=np.zeros((3,len(ws),720),np.int64);co[0]=f.sg
        for t,idx in [(z[2],quad),(z[1],tri),*[(z[0],pair[:,j]) for j in range(7)]]:
            x=t[idx,:,0];y=t[idx,:,1]
            co[2]=(co[2]*x+co[1]*y)%P
            co[1]=(co[1]*x+co[0]*y)%P
            co[0]=co[0]*x%P
        out.append(co.sum(axis=2)%P)
        if s==0:
            ref=f.raw(np.array([(a[0]+2*a[1])%P]))
            for old,actual in zip(z,ref):assert np.array_equal((old[:,:,0]+2*old[:,:,1])%P,actual[:,:,0]%P)
    return np.array(out).reshape(-1,len(ws))
def rank(a):return nmod_mat(np.asarray(a,dtype=np.int64).tolist(),P).rank()
def run(N):
    src=W/'B5-one-soft-hook.json';ws=json.loads(src.read_bytes())['words'];f=Hook(6)
    path=W/'B6-one-origin-orders.json'
    d=json.loads(path.read_bytes()) if path.exists() else dict(prime=P,sha256=sha256(src.read_bytes()).hexdigest(),values=[])
    assert d['sha256']==sha256(src.read_bytes()).hexdigest();start=len(d['values'])//3
    from B6_io import save
    for first in range(start,N,8):
        dat=moment_samples(f,ws,first,min(N-first,8));d['values']+=dat.tolist();a=np.array(d['values'])
        d['ranks']=[rank(a.reshape(-1,3,len(ws))[:,:u].reshape(-1,len(ws))) for u in (1,2,3)]
        corner=W/'B6-one-origin-corners-all-0.json'
        if corner.exists():
            rows=np.array([[int(z)%P for z in u] for u in json.loads(corner.read_bytes())['rows'].values()])
            co=np.vstack((a,rows));d['ranks_with_corners']=[rank(np.vstack((a,rows[:n]))) for n in (1,5,6)]
        save(path,d);print(len(a)//3,d['ranks'],d.get('ranks_with_corners'),flush=True)
if __name__=='__main__':run(int(sys.argv[1]) if sys.argv[1:] else 96)

