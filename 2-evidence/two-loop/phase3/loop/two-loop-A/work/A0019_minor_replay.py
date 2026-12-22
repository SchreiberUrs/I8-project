"""Independent exact determinant and explicit permutation checks of two ambient matrices."""
from hashlib import sha256
from pathlib import Path
from random import Random
from time import perf_counter
import json
import sys
import physical_gravitino_cut
import numpy as np
from A0019_curvature_span import ROOT,PAIR,PERMS,packet
from A0019_nine_forms import pack_values
from A0019_forms_span import UV,JJ,AB
from A0019_forms_extend import extra
from A0013_angular_transfer import controls

def det(M,p):
    """Ordinary Gaussian elimination, no FLINT or floating arithmetic."""
    a=M.astype(np.int64)%p
    n=len(a);v=1
    for j in range(n):
        choices=np.flatnonzero(a[j:,j])
        if not len(choices):return 0
        k=j+choices[0]
        if j!=k:a[[j,k]]=a[[k,j]];v=-v
        pivot=int(a[j,j]);v=v*pivot%p
        q=a[j+1:,j]*pow(pivot,-1,p)%p
        a[j+1:,j:]=(a[j+1:,j:]-q[:,None]*a[j,j:])%p
    return v

def curvature_entry(z,p,f,c):
    s=np.unravel_index(c,(15,15,15));out=0
    for m in range(8):
        I=np.array([i for i in range(8) if i!=m])[PERMS].T
        x=z['cov'][f,I[2],I[5]];y=z['cov'][f,I[3],I[6]]
        # Distinct from the tensor's Einstein summation and block multiply.
        h=np.zeros(I.shape[1],dtype=np.int64)
        for j in range(4):
            for k in range(4):
                h=(h+x[:,j]*z['marks'][f,m,I[4],j,k]%p*y[:,k])%p
        t=h*z['w'][f,I[0],I[1]]%p*z['det'][I[0],I[1],I[2],I[3]]%p
        for k,slot in enumerate((4,5,6)):
            a,b=PAIR[k][s[k]];t=t*z['e'][f,I[slot],I[a],I[b]]%p
        out+=int(t.sum())
    return 192*out%p

def forms_entry(z,extended,p,f,label):
    e,d,K,L,weights,_,_=z
    w,c=label
    u,v,j,a,b=np.unravel_index(c,(5,5,6,4,4))
    u,v,j,a,b=UV[u],UV[v],JJ[j],AB[a],AB[b]
    out=0
    for m in range(8):
        I=np.array([i for i in range(8) if i!=m])[PERMS].T
        t=d[f,I[0],I[1]].copy()
        for i,k,l in ((2,u,3),(3,v,2),(5,a,6),(6,b,5)):
            t=t*e[f,I[i],I[k],I[l]]%p
        for oa,g in enumerate(weights):
            marked=L[oa,f,m,I[4],I[j]] if w==-1 else extended[oa,f,I[4],I[j],I[w]]
            part=t*K[oa,f,m,I[0],I[1]]%p*marked%p
            out+=int(g)*int(part.sum())
    return out%p

def main():
    p=int(sys.argv[1]);t=perf_counter();rng=Random(5842);receipts={}
    files=[ROOT/f'A0019-{k}-{p}.npz' for k in ('curvature-span','forms-extend')]
    for typ,file in enumerate(files):
        controls()
        arc=np.load(file);A=arc['matrix'].astype(np.int64);rp=arc['pivot_rows']
        cp=arc['pivot_columns'] if typ==0 else np.arange(len(rp))
        D=det(A[np.ix_(rp,cp)],p)
        expected=json.loads(file.with_suffix('.json').read_bytes())['minor']
        assert D==expected!=0
        if typ==0: z=packet(p)
        else:z=pack_values(p);ext=extra(p)
        entries=[];idx=rng.sample(range(len(cp)),14)
        if typ:idx+=[0,len(cp)-1,len(cp)-2]
        for k,c in enumerate(idx):
            f=rng.randrange(A.shape[0]);col=int(cp[c])
            a=curvature_entry(z,p,f,col) if typ==0 else forms_entry(z,ext,p,f,arc['labels'][col])
            assert a==A[f,col],(typ,p,f,col,a,A[f,col])
            entries.append([f,col,a])
        receipts[file.name]=dict(sha256=sha256(file.read_bytes()).hexdigest(),determinant=D,checks=entries)
    print(json.dumps(dict(prime=p,receipts=receipts,seconds=perf_counter()-t),indent=2))
if __name__=='__main__':main()
