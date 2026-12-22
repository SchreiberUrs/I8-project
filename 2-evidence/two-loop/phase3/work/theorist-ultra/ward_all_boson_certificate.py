"""Exact sign-compression bound for a single nine-leg physical parity mask at a rank-three momentum tuple."""
from fractions import Fraction as F
from itertools import combinations
from math import ceil
from pathlib import Path
from hashlib import sha256
import os,sys,json,numpy as np
if os.environ.get('I8_FLINT_PATH'):sys.path.insert(0,os.environ['I8_FLINT_PATH'])
from flint import fmpz_mat,fmpq_mat
ROOT=Path(__file__).resolve().parent
A=[[0,-3,78,-9,-15,28,32,33,8],[3,0,42,-20,7,1,9,-8,8],[-78,-42,0,41,34,-49,-91,-81,-51],[9,20,-41,0,-14,-27,-18,3,-9],[15,-7,-34,14,0,12,32,19,-16],[-28,-1,49,27,-12,0,-3,-10,4],[-32,-9,91,18,-32,3,0,-9,17],[-33,8,81,-3,-19,10,9,0,6],[-8,-8,51,9,16,-4,-17,-6,0]]
def orth(A,p):
    n=len(A);I=fmpz_mat([[int(i==j) for j in range(n)] for i in range(n)]);M=fmpz_mat(A);assert M.transpose()==-M
    U=fmpq_mat(p*I+M).inv()*fmpq_mat(p*I-M);N,h=U.numer_denom();h=int(h);assert N.transpose()*N==h*h*I
    return np.array(N.tolist(),dtype=object).astype(object),h
def coefficient(U,h,r):
    U=np.array([[int(v) for v in row] for row in U],dtype=object);n=len(U);T=list(combinations(range(n),r+2));J=list(combinations(range(4,n),r))
    re=[];im=[]
    for t in T:
        v=[];w=[]
        for j in J:
            def minor(i,k):return int(fmpz_mat([[U[a,b] for b in (i,k)+j] for a in t]).det())
            v.append(minor(0,2)-minor(1,3));w.append(minor(0,3)+minor(1,2))
        re.append(v);im.append(w)
    X=np.array(re,dtype=object);Y=np.array(im,dtype=object);den=2*h**(r+2)
    assert np.array_equal(X.T@X+Y.T@Y,den**2*np.eye(len(J),dtype=object)) and not np.any(X.T@Y-Y.T@X)
    return np.array([sum(1<<i for i in t) for t in T]),X,Y,den**2
def positive(H):
    # Exact Sylvester criterion via fraction-free symmetric elimination.
    a=[[int(i) for i in row] for row in H];n=len(a);d=1
    for k in range(n):
        v=a[k][k]
        if v<=0:return False
        for i in range(k+1,n):
            for j in range(i,n):
                z=(v*a[i][j]-a[i][k]*a[k][j])//d
                a[i][j]=z;a[j][i]=z
        d=v
    return True
def proof(save):
    n=9;U,h=orth(A,20);Fden=10**7;precision=10000;top=np.zeros(255,dtype=np.int64);checks=0;sets=[]
    for r in range(6):
        masks,X,Y,den=coefficient(U,h,r);k=X.shape[1];I=np.eye(2*k,dtype=np.int64)
        vals=[]
        for D in range(1,256):
            s=np.array([(-1)**(int(z)&D).bit_count() for z in masks],dtype=object)[:,None]
            C=X.T@(s*X)+Y.T@(s*Y);E=X.T@(s*Y)-Y.T@(s*X)
            # Floor each independent Hermitian coefficient; reconstruct its Hermitian transpose.
            c=np.array((C*Fden)//den,dtype=np.int64);upper=np.triu(np.array((E*Fden)//den,dtype=np.int64),1);e=upper-upper.T
            M=np.block([[c,-e],[e,c]])
            # The entrywise realification error is below 1/Fden; each row has <=2*k entries.
            guess=ceil(float(max(abs(np.linalg.eigvalsh(M.astype(float))))/Fden*precision))+2
            v=guess*(Fden//precision)-2*k
            assert positive(v*I-M) and positive(v*I+M)
            vals.append(guess);checks+=2
        top=np.maximum(top,vals);sets.append(vals)
    numerator=sum(int(j)**8 for j in top);den=precision**8;assert numerator<den
    # For a nonempty proper subset, its mass is determined by a 2x2 spinor Gram determinant.
    X=[[complex(int(v)) for v in row[:4]] for row in U]
    # Use integer pairs for all scattering checks; a point coincident with a proper mass pole is permitted for rank,
    # but here the chosen generic witness also avoids all 2- through 7-leg poles.
    P=[(int(row[0]),int(row[1]),int(row[2]),int(row[3])) for row in U]
    def mul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
    def add(a,b):return (a[0]+b[0],a[1]+b[1])
    mats=[(mul(q[:2],q[:2]),mul(q[:2],q[2:]),mul(q[2:],q[2:])) for q in P];ps=0
    for m in range(512):
        if m!=511 and not 2<=m.bit_count()<=7:continue
        g=[(0,0)]*3
        for j,v in enumerate(mats):
            if m>>j&1:g=[add(x,y) for x,y in zip(g,v)]
        if m==511:assert g==[(0,0)]*3
        else:assert mul(g[0],g[2])!=mul(g[1],g[1]);ps+=1
    out=dict(cayley_integer_skew=A,cayley_scale=20,orthogonal_common_denominator=str(h),spinors='(U0+i U1, U2+i U3), momentum lambda lambda^T',proper_mass_checks=ps,oscillator_flavours=8,
             degree_kernel_dimensions=[1,5,10,10,5,1],realification_quantization=Fden,spectral_bound_denominator=precision,exact_positive_definite_tests=checks,
             sign_representatives_1_to_255_uppers=top.tolist(),eighth_sum_numerator=str(numerator),eighth_sum_denominator=str(den),eighth_sum_float=numerator/den)
    if save:(ROOT/'ward-all-boson-nine.json').write_text(json.dumps(out,indent=2)+'\n',encoding='ascii')
    print('certified sum',numerator,'/',den,'=',numerator/den,'positive matrix tests',checks,'proper masses',ps,flush=True)
if __name__=='__main__':proof('--save' in sys.argv)

