"""Check the exact one-flavour simplex compression against its exterior reflection formula."""
import os,sys,json
from itertools import combinations
from math import comb
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import numpy as np
if os.environ.get('I8_FLINT_PATH'):sys.path.insert(0,os.environ['I8_FLINT_PATH'])
from flint import fmpz_mat
ROOT=Path(__file__).resolve().parent
def minors(X,k):
    I=list(combinations(range(len(X)),k));J=list(combinations(range(len(X[0])),k));return np.array([[int(fmpz_mat([[int(X[i][j]) for j in b] for i in a]).det()) for b in J] for a in I],dtype=object) if k else np.array([[1]],dtype=object)
def run(save):
    W=np.vstack([np.eye(5,dtype=int),-np.ones((1,5),dtype=int)]);full=np.column_stack((np.ones(7,dtype=int),np.vstack((W,np.zeros((1,5),dtype=int)))));counts=0
    for r in range(6):
        J=[j for j,b in enumerate(combinations(range(6),r+1)) if 0 in b]
        X=minors(full,r+1)[:,J];inds=[sum(1<<i for i in s) for s in combinations(range(7),r+1)]
        weight=np.array([6 if i&64 else 1 for i in inds],dtype=object)
        Gram=minors(W.T@W,r)
        assert np.array_equal(X.T@(weight[:,None]*X),12*Gram)
        for m in range(64):
            signs=np.array([(-1)**(m&i).bit_count() for i in inds],dtype=object);C=X.T@((weight*signs)[:,None]*X)
            spatial=[i for i in range(6) if not m>>i&1];s=len(spatial)
            if not s:assert not C.any()
            else:
                Z=-s*W.copy();Z[spatial]+=2*(s*W[spatial]-W[spatial].sum(axis=0))
                ans=2*s*Gram@minors(Z[:5],r)
                assert np.array_equal(s**r*C,ans)
            counts+=1
    f=ROOT/'ward-simplex-irreps-1009.json';e=ROOT/'ward-simplex-exceptional-2017.json'
    regs=list(json.loads(f.read_bytes()).values());extra=json.loads(e.read_bytes())
    assert len(regs)==45 and len(extra)==2
    for a in range(9):
        for b in range(a+1):
            v=[z for z in regs+extra if z['weight']==[a,b]];d=(2*a+3)*(2*b+1)*(a-b+1)*(a+b+2)//6
            assert all(max(z['total_ranks'][t] for z in v)==d for t in range(2))
    z=dict(one_flavour_compression_checks=counts,highest_weights=45,determinant_extensions=2,full_rank_cases=90,largest_irrep=2090,
        rank_receipt_sha256=sha256(f.read_bytes()).hexdigest(),cross_prime_receipt_sha256=sha256(e.read_bytes()).hexdigest(),simplex_weights=[1,1,1,1,1,1,-6],hard_spinor_square_coefficients=[-7,-42])
    if save:(ROOT/'ward-simplex-two-fixed.json').write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print(z,flush=True)
if __name__=='__main__':run('--save' in sys.argv)

