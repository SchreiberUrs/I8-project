"""Blocked finite-field row elimination, optionally preserving target rows for membership checks."""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import json,sys
import numpy as np
from hashlib import sha256
from time import monotonic
from clebsch_upper_projection import inverse,pivots,hc,cov

def eliminate(A,B,p,block=40):
    A=np.asarray(A,dtype=np.int64);B=np.asarray(B,dtype=np.int64);labels=np.arange(len(A))
    cols=[];rows=[];st=monotonic()
    for j in range(0,A.shape[1],block):
        k=min(j+block,A.shape[1])
        ip=pivots(A[:,j:k].T,p)[0] if len(A) else []
        if not ip:continue
        jp=pivots(A[ip,j:k],p)[0];jp=np.array(jp)+j;assert len(jp)==len(ip)
        rows.extend(map(int,labels[ip]));cols.extend(map(int,jp))
        P=inverse(A[np.ix_(ip,jp)],p)
        keep=np.ones(len(A),bool);keep[ip]=False;labels=labels[keep]
        U=A[ip,k:].astype(np.float64);D=A[keep]
        assert (p-1)**2*len(ip)<2**53
        for T in (D,B):
            coeff=(T[:,jp]@P%p).astype(np.float64)
            T[:,k:]=(T[:,k:]-(coeff@U).astype(np.int64))%p
            T[:,j:k]=(T[:,j:k]-(coeff@A[ip,j:k].astype(np.float64)).astype(np.int64))%p
        assert not np.any(D[:,j:k]);A=D
    return rows,cols,B

def check(p=1009):
    f=hc.HERE/('clebsch-nine-angular-'+str(p)+'.npz');d=np.load(f)
    a=d['angular'];b=d['baseline'].astype(np.int64);D=json.loads((hc.HERE/'clebsch-regular-detector.json').read_bytes())
    n=np.array([int(v)%p for v in D['numerators']],np.int64)*pow(int(D['denominator']),-1,p)%p
    assert np.array_equal(b,np.load(hc.HERE/('clebsch-nine-form-'+str(p)+'.npz'))['rows'])
    st=monotonic();rows,cols,rem=eliminate(a,b.copy(),p);rr=cov.rank(rem,p)
    v=n@rem%p;print('angular rank',len(rows),'extra from all baseline rows',rr,'unadjusted target survives',bool(np.any(v)),'nonzero residual target columns',np.count_nonzero(v),'elapsed',round(monotonic()-st,1),flush=True)
    return rows,cols,rem
if __name__=='__main__':check(*map(int,sys.argv[1:]))

