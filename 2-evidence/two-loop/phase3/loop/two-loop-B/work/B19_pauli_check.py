"""Directional Taylor checks of the complete world-index Pauli endpoints by finite polarization."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb,factorial,prod
from time import perf_counter
import gzip
import numpy as np
from B19_pauli_data import WORK,HIDX,CIDX,FIDX,SIDX,ETA,DUAL,EX,E2I,background,publish,sign
from B19_pauli_sew import SIZE,rows
import argparse


def w4(vs,d):
    # A literal exterior product of the four transformed vectors, as a polynomial
    # in one scalar. Only total degrees through d enter the answer.
    z={0:[1]+[0]*d}
    for vec in vs:
        nxt={}
        for m,coeff in z.items():
            for a in range(11):
                if m>>a&1:continue
                poly=vec[:,a]
                if not any(poly):continue
                mask=m|(1<<a);sg=sign(m,1<<a)
                sums=nxt.setdefault(mask,[0]*(d+1))
                for i,c in enumerate(coeff):
                    if c:
                        for j in range(d+1-i):
                            if poly[j]:sums[i+j]+=sg*c*int(poly[j])
        z=nxt
    return z


def at_h(H,vecs,P,d,idx):
    powers=[np.eye(11,dtype=object)]
    for _ in range(d):powers.append(H@powers[-1])
    frames=[np.stack([(-1)**k*comb(2*k,k)*(a@v) for k,a in enumerate(powers)]) for v in vecs]
    vol=[Q(1)]
    for k in range(1,d+1):
        v=sum(Q((-1)**(j-1)*4**j*int(np.trace(powers[j])),2)*vol[k-j] for j in range(1,k+1))/k
        assert v.denominator==1;vol.append(v)
    forms=w4(frames[2:],d)
    # The flat Pauli tensor is evaluated without taking any derivative of it.
    acc=0
    for mask,f in forms.items():
        A=P[:,:,idx[mask]]
        left=frames[0]@A@frames[1].T
        for a in range(d+1):
            for b in range(d+1-a):
                z=int(left[a,b])
                if z:acc+=z*sum(int(vol[d-a-b-u])*f[u] for u in range(d-a-b+1))
    return acc


def run():
    h=background();eye=np.eye(11,dtype=np.int64)
    flat=gzip.decompress((WORK/'B19-pauli-flat-4.bin.gz').read_bytes())
    vv=np.frombuffer(flat[:176],dtype='<i4').reshape(4,11);P=np.frombuffer(flat[176:],dtype='<i4').reshape(6,11,11,330)
    idx={sum(1<<a for a in t):i for i,t in enumerate(FIDX)}
    with gzip.open(WORK/'B19-pauli-endpoints-4-full.bin.gz','rb') as f:
        open0=np.frombuffer(f.read(SIZE*8),dtype='<i8').reshape(-1,165,18)
    # Nongeneric sparse directions give a fast check of all seven derivatives.
    # Different open slots and a decomposable three-form test both gamma blades.
    candidates=[[(4,7,1),(9,2,2),(5,0,-1)],[(4,3,-1),(9,8,1),(0,6,1)]]
    vars=[]
    for candidates0 in candidates:
        A=np.zeros((11,11),dtype=np.int64)
        for i,j,v in candidates0:A[i,j]=A[j,i]=v
        vars.append(A)
    rng=np.random.default_rng(1903)
    # Choose a nonzero three-form component of the open tensor for each degree.
    vv2=[a[tuple(np.array(HIDX).T)] for a in vars]
    weighted=np.outer(vv2[0],vv2[1]);coeff=[]
    for case in [(0,0,0),(1,0,0),(1,1,0),(2,1,0),(1,1,1),(2,2,1)]:
        s=E2I[case]
        ref=np.einsum('i,ik->k',weighted.ravel(),open0[rows.ravel(),:,s])
        nz=np.flatnonzero(ref)
        assert len(nz),case
        c=int(nz[int(rng.integers(len(nz)))]);vecs=[vv[0],vv[1],eye[4],*(eye[i] for i in CIDX[c])]
        directions=[x for num,x in zip(case,h) for _ in range(num)]+[ETA@v for v in vars]
        d=len(directions);total=0
        # Group duplicate parallel metrics before the binomial inclusion-exclusion.
        from itertools import product
        for z in product(*(range(k+1) for k in (*case,1,1))):
            H=sum((x*m for x,m in zip(z,[*h,*(ETA@v for v in vars)])),np.zeros((11,11),dtype=np.int64))
            multiplicity=prod(comb(k,n) for k,n in zip((*case,1,1),z))
            total+=(-1)**(d-sum(z))*multiplicity*at_h(H.astype(object),vecs,P[0].astype(object),d,idx)
        want=int(ref[c])*prod(factorial(t) for t in case)
        assert total==want,(case,CIDX[c],total,want)
        coeff.append([case,CIDX[c],str(want)])
    return {'directional_coefficients':coeff,'method':'integer inclusion-exclusion and univariate determinant/Clifford exterior series'}


if __name__=='__main__':
    args=argparse.ArgumentParser();args.add_argument('--verify',action='store_true');opt=args.parse_args()
    start=perf_counter();z=run();publish('B19-pauli-check.json',z,opt.verify);print(z,round(perf_counter()-start,3))

