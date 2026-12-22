"""Vary the derivative in the neutral E strength paired with the screened spin variation.

This variation keeps the forcing of X and Y intact. A neutral X cannot
provide the vertical contraction in B, and a neutral Y with marked E
cannot provide one to both F and G. All 2,400 column labels per source
are genuine local contractions. Append enough independent blocks.
"""
from fractions import Fraction as Q
from pathlib import Path
from time import perf_counter
import hashlib
import json
import sys
import physical_gravitino_cut
import numpy as np
from flint import nmod_mat
from A0019_forms_span import UV,JJ,AB,ROOT,controls,PERMS,pack_values
from A0019_nine_forms import chart,vp,weight,wedge,vec,blade,form,interior,inner,lower,residue

def extra(p,external=None):
    H,A,P=chart();data=json.loads((ROOT/'A0012-onepoint-contact.json').read_bytes())['charged']
    fixtures,_=vp.load_public() if external is None else external
    pol=np.array([r[2] for r in fixtures],dtype=np.int64)
    L=np.zeros((8,8,4,8,8),dtype=np.int64)
    for oa,item in enumerate(data):
        s=9-oa//4
        marked={int(k):Q(v) for k,v in item['physical']['C'] if weight(int(k))==-1}
        F=wedge(blade(vec(H[s])),marked)
        left=[interior(vec(v),F) for v in H[:8]]
        for m in range(8):
            for t in range(4):
                pot=form(H[m],tuple(int(j==t) for j in range(5)))[1][1]
                f=wedge(blade(vec(H[m])),pot)
                for w in range(8):
                    right=lower(interior(vec(H[w]),f))
                    for j in range(8):L[oa,m,t,j,w]=residue(inner(left[j],right),p)
    return np.einsum('fmt,omtjw->ofmjw',pol,L)%p

def span(z,extended,p,source):
    e,d,K,_,weights,sw,tests=z
    out=np.zeros((len(sw),25,6,16),dtype=np.int64)
    active=0
    assert len(PERMS)*(p-1)**2 < 2**53
    for m in range(8):
        controls()
        I=np.array([i for i in range(8) if i!=m])[PERMS].T
        for f in range(len(sw)):
            H=I[:,np.flatnonzero(d[f,I[0],I[1]])]
            if not H.size:continue
            k=K[:,f,m][:,H[0],H[1]]*weights[:,None]%p
            l=extended[:,f][:,H[4],H[np.array(JJ)],H[source]]
            q=(k[:,None,:]*l).sum(axis=0)%p
            q=q*d[f,H[0],H[1]][None,:]%p
            good=np.flatnonzero(np.any(q!=0,axis=0))
            if not len(good):continue
            active+=len(good)
            D=H[:,good];q=q[:,good].T
            x=e[f,D[2],D[np.array(UV)],D[3]]
            y=e[f,D[3],D[np.array(UV)],D[2]]
            left=(x[:,None,:]*y[None,:,:]%p).reshape(25,-1).astype(np.float64)
            a=e[f,D[5],D[np.array(AB)],D[6]]
            b=e[f,D[6],D[np.array(AB)],D[5]]
            ab=(a[:,None,:]*b[None,:,:]%p).reshape(16,-1).T
            right=(q[:,:,None]*ab[:,None,:]%p).reshape(-1,96).astype(np.float64)
            out[f]+=(left@right).astype(np.int64).reshape(25,6,16)%p
    return out.reshape(len(sw),-1)%p,active

def main():
    p=int(sys.argv[1]);sources=list(map(int,sys.argv[2:])) or [0,2,5,1,3,6]
    t=perf_counter();archive=np.load(ROOT/f'A0019-forms-span-{p}.npz')
    selected=archive['pivot_columns'].tolist()
    basis=archive['matrix'][:,selected].astype(np.int64)
    labels=[[-1,c] for c in selected];log=[]
    z=pack_values(p);L=extra(p)
    for s in sources:
        u=perf_counter();block,active=span(z,L,p,s)
        M=np.column_stack((basis,block))
        R,rank=nmod_mat(M.tolist(),p).rref()
        cols=[next(j for j in range(R.ncols()) if R[i,j]) for i in range(rank)]
        assert cols[:len(labels)]==list(range(len(labels)))
        added=[c-len(labels) for c in cols[len(labels):]]
        basis=M[:,cols];labels.extend([s,v] for v in added)
        log.append(dict(source=s,rank=rank,added=added,active=active,seconds=perf_counter()-u))
        if rank==len(z[-2]):break
    T,rt=nmod_mat(basis.T.tolist(),p).rref()
    rows=[next(j for j in range(T.ncols()) if T[i,j]) for i in range(rt)]
    det=int(nmod_mat(basis[rows].tolist(),p).det());assert det
    path=ROOT/f'A0019-forms-extend-{p}.npz'
    np.savez_compressed(path,matrix=basis.astype(np.uint32),pivot_rows=rows,labels=np.array(labels,dtype=np.int64))
    print(json.dumps(dict(prime=p,rank=rt,minor=det,matrix_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
       initial_rank=len(selected),blocks=log,seconds=perf_counter()-t),indent=2))
if __name__=='__main__':main()
