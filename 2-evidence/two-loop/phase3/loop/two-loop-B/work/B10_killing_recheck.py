"""Independent Jordan-Wigner matrices, physical pair residuals and Killing spinors of the neutral fixtures."""
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import combinations
from math import gcd,lcm
from pathlib import Path
from time import perf_counter
from zipfile import ZipFile
import json
import numpy as np
from B10_contact_exact import W,PACK,SEP,D2,neutral,strength,sg
from B10_normal_trace import fmpq_mat

def dual(a):
    return a+5 if a<5 else a-5 if a<10 else 10
def jordan_wigner():
    ident=np.eye(2,dtype=np.int64);parity=np.diag([1,-1])
    remove=np.array([[0,2],[0,0]],dtype=np.int64);insert=np.array([[0,0],[1,0]],dtype=np.int64)
    g=[]
    for i in range(11):
        m=np.array([[1]],dtype=np.int64)
        for j in reversed(range(5)):
            factor=parity if i==10 or j<i%5 else ident if j>i%5 else remove if i<5 else insert
            m=np.kron(m,factor)
        g.append(m)
    return g
G=jordan_wigner();E=np.eye(32,dtype=np.int64);eps=E[:,0]
@cache
def blade(ids):
    if not ids:return E
    rest=blade(ids[1:]);v=G[ids[0]]
    s=v@rest+(-1)**(len(ids)-1)*rest@v
    assert not np.any(s%2)
    return s//2
def cliff(form):
    return sum((v*blade(tuple(w)) for w,v in form.items()),0*E)
def slash(h):
    return sum((v*g for v,g in zip(h,G) if v),0*E)
def integer_kernel(matrix,n):
    # Clear redundant rows while retaining the full rational kernel.
    a=matrix.reshape(-1,n);a=a[np.any(a,axis=1)]
    if not len(a):return np.eye(n,dtype=np.int64)
    a=np.unique(a,axis=0);red,r=fmpq_mat(a.tolist()).rref()
    piv=[next(j for j in range(n) if red[i,j]) for i in range(r)]
    cols=[]
    for j in range(n):
        if j in piv:continue
        v=[Q() for _ in range(n)];v[j]=Q(1)
        for i,p in enumerate(piv):v[p]=-Q(str(red[i,j]))
        den=lcm(*(x.denominator for x in v));cols.append([int(x*den) for x in v])
    return np.array(cols,dtype=np.int64).reshape(n-r,n).T
@cache
def wave(h,a):
    C={}
    for i,t in enumerate(a):
        for w,z in neutral(h,i).items():C[w]=C.get(w,0)+t*z
    C={w:t for w,t in C.items() if t}
    F=strength(h+(0,)*6,C);fs=cliff(F)
    alg=np.array([3*fs@G[dual(j)]-G[dual(j)]@fs for j in range(11)])
    alpha={w[:2]:v for w,v in C.items()};assert all(w[-1]==9 for w in C)
    return alg,cliff(C),alpha
def wedge4(x,y):
    return sum(i*j*sg(a+b) for a,i in x.items() for b,j in y.items() if len(set(a+b))==4)
def kse_basis(H,A):
    eye=E.copy();n=32
    anchor=[next(i for i,v in enumerate(h) if v) for h in H]
    # Every actual single-wave anchor is +1. Store 24 times the first compensator.
    assert all(h[j]==1 for h,j in zip(H,anchor))
    X=[-a[j] for a,j in zip(A,anchor)]
    c=np.array(A)
    B0=integer_kernel(c,n)
    one=c+np.array(H)[:,:,None,None]*np.array(X)[:,None,:,:]
    B1=integer_kernel(one,n)
    X1=[v@B1 for v in X]
    ob=[];allres=[]
    for i in range(8):
        for j in range(i,8):
            h=H[i]+H[j];ax=next(k for k,v in enumerate(h) if v)
            rr=A[i]@X1[j]+A[j]@X1[i]
            allres.append(rr)
            ob.append(h[ax]*rr-h[:,None,None]*rr[ax])
    B2=integer_kernel(np.array(ob),B1.shape[1])
    # On this smaller space check whether the first compensators solve even
    # the quadratic equations directly, with no second compensators.
    res=np.array(allres)@B2
    return B0,B1,B1@B2,not np.any(res)
def main():
    tick=perf_counter()
    with ZipFile(PACK) as z:hard=[tuple(h) for h in json.loads(z.read('d9-ordinary-cut-coverage.json'))['geometries'][0]['center'][:8]]
    with ZipFile(SEP) as z:fx=json.loads(z.read('compact-fixed-reference-tests.json'))['fixtures']
    with ZipFile(D2) as z:weights=list(map(int,json.loads(z.read('d2-source-only-dual.json'))['raw_integer_covector']))
    H=[np.array(h+(0,)*6,dtype=np.int64) for h in hard];prior=W/'B10-neutral-killing.json';ref=json.loads(prior.read_bytes())
    V=blade((5,6,7,8))@eps;hist={};fixed=0;nonzero=0;allpairs=0;keys={};miss=0
    for row,wt in enumerate(weights):
        if not wt:continue
        data=[wave(h,tuple(a)) for h,a in zip(hard,fx[row][2][:8])]
        A,C,S=zip(*data);single=[p@eps for p in C]
        for i in range(8):assert not np.any(A[i]@eps+6*H[i][:,None]*single[i])
        n=0
        for i,j in combinations(range(8),2):
            p=H[i]+H[j];vol=wedge4(S[i],S[j])
            rr=A[i]@single[j]+A[j]@single[i]  # 96 times the quadratic variation
            q=slash(tuple(p));spin=G[9]@q@V
            assert not np.any(q@spin) and not np.any(G[9]@spin)
            assert not np.any(rr[:9]) and not np.any(rr[10:]) and np.array_equal(rr[9],-6*vol*spin)
            if vol:
                assert np.any(spin) and p[:4].any() and not p[9]
                n+=1
            allpairs+=1
        assert n==ref['obstructed_pair_counts'][str(row)]
        fixed+=int(n==0);nonzero+=n
        B0,B1,B2,through=kse_basis(H,A)
        key=','.join(map(str,(B0.shape[1],B1.shape[1],B2.shape[1],int(through))))
        hist[key]=hist.get(key,0)+1
        if key not in keys:
            keys[key]=dict(row=row,constant=B0.T.tolist(),first=B1.T.tolist(),through_second=B2.T.tolist())
        miss+=int(not through)
    dst=W/'B10-killing-recheck.json'
    src=(Path(__file__),prior,PACK,SEP,D2,W/'B10_contact_exact.py')
    dst.write_text(json.dumps(dict(first_second_constant_dimensions_header=['constant','first integrable','second integrable','first compensation exact on second kernel'],
      all_fixtures_dimension_histogram=hist,representatives=keys,detector_rigid_spinor_Killing_rows=fixed,
      checked_distinct_pairs=allpairs,nonzero_physical_spin_waves=nonzero,rows_with_further_compensation_needed=miss,
      normalized_wave='residual^a = -volume/16 * u^a slash(u) slash(p) slash(Omega_4) epsilon_0',
      inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in src}),indent=2)+'\n',encoding='utf-8')
    print(hist,allpairs,nonzero,miss,round(perf_counter()-tick,2),sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()

