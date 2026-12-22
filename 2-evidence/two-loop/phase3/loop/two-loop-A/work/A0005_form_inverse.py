"""Assemble the full 392-by-392 free form Hessian directly from the gauge fermion.
Check its covariant inverse at general nonnull p, with differentiated left fields
at -p and the graded reverse entries formed explicitly.
"""
from itertools import combinations
from hashlib import sha256
from math import comb
from pathlib import Path
import json
import numpy as np
from A0005_free import FORMS, FORM_BLOCKS
from physical_gravitino_cut import fmpz_mat


def build(p):
    n=len(p); q=sum(x*x for x in p)
    dirs=[list(combinations(range(n),r)) for r in range(5)]
    W=[]
    for r in range(4):
        pos={a:i for i,a in enumerate(dirs[r])}
        out=np.zeros((len(dirs[r+1]),len(dirs[r])),dtype=int)
        for i,inds in enumerate(dirs[r+1]):
            for j,k in enumerate(inds):
                out[i,pos[inds[:j]+inds[j+1:]]]=(-1)**j*p[k]
        W.append(out)
    assert all(not np.any(W[r+1]@W[r]) for r in range(3))
    for r in range(1,4):
        assert np.array_equal(W[r].T@W[r]+W[r-1]@W[r-1].T,q*np.eye(len(dirs[r]),dtype=int))
    ix={}; offset=0
    for name,(rank,gh) in FORMS.items():
        width=comb(n,rank)
        ix[name]=slice(offset,offset+width); offset+=width
    K=np.zeros((offset,offset),dtype=int);G=K.copy()

    def term(x,y,block,power):
        X,Y=ix[x],ix[y]
        # For order one the entries are partial isometries of square q.
        # Order-two blocks have square q times themselves. G is stored times q^2.
        scaled_inv=block.T*(q if power==1 else 1)
        K[X,Y]+=block;G[Y,X]+=scaled_inv
        if x!=y:
            transpose_sign=(-1)**((FORMS[x][1]*FORMS[y][1]+power)%2)
            K[Y,X]+=transpose_sign*block.T
            G[X,Y]+=transpose_sign*scaled_inv.T
    term('A','A',W[3].T@W[3],2)
    for r,phi,next_ghost in [(2,'A','c2'),(1,'c2','c1'),(0,'c1','c0')]:
        bar='bar'+str(r)
        term('b'+str(r),phi,W[r].T,1)
        stat=(-1)**(FORMS[bar][1]%2)
        term(bar,next_ghost,stat*(W[r].T@W[r]),2)
    # First-field derivatives in the last three terms of the gauge fermion.
    for x,y,b,pi in [('bar2','eta1','b2','pi1'),('bar1','eta_plus','b1','pi_plus'),
                      ('eta1','eta_minus','pi1','pi_minus')]:
        rank=FORMS[y][0]
        term(b,y,-W[rank],1)
        term(x,pi,-(-1)**(FORMS[x][1]%2)*W[rank],1)
    K=fmpz_mat(K.tolist()); G=fmpz_mat(G.tolist())
    I=fmpz_mat((q*q*np.eye(offset,dtype=int)).tolist())
    assert K*G==I and G*K==I
    return dict(p=p,q=q,order=offset,inverse_denominator=q*q,two_sided=True)


if __name__=='__main__':
    print(json.dumps(dict(script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                     checks=[build([1,-1,2,0,0,1,0,2,0,0,-1]),build([0,0,1,0,0,0,0,0,0,0,0])]),indent=2))
