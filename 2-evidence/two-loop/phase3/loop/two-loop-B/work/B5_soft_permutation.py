"""Soft permutation representation on the intrinsic local Ward groups."""
from B5_soft_tate_maps import *
from itertools import permutations
import os,sys,subprocess
def permutation(g,perm):
    offsets={};n=0
    for d in configs(g):
        for a in weightlist[g]:
            h=highest(d,a);offsets[d,a]=slice(n,n+h.shape[1]);n+=h.shape[1]
    J=np.zeros((n,n),np.int64)
    for (d,a),ss in offsets.items():
        h=highest(d,a)
        if not h.shape[1]:continue
        e=tuple(d[j] for j in perm);src,_=basis(d,a);_,ix=basis(e,a)
        sign=(-1)**sum(d[i]*d[j] for ii,i in enumerate(perm) for j in perm[ii+1:] if i>j)
        y=np.zeros_like(h)
        y[[ix[tuple(v[j] for j in perm)] for v in src]]=sign*h
        J[offsets[e,a],ss]=msolve(highest(e,a),y)
    return J
def null(A):
    h,cs,_=rr(A,P);fs=sorted(set(range(A.shape[1]))-set(cs))
    x=np.zeros((A.shape[1],len(fs)),np.int64);x[fs]=np.eye(len(fs),dtype=np.int64);x[cs]=-h[:,fs]%P
    return x
def case():
    A=make(1);D=make(2);_,cs,_=rr(A,P);A=A[:,cs];n=A.shape[1]
    X=np.column_stack((A,null(D)));_,cs,_=rr(X,P);X=X[:,cs]
    for p in permutations(range(4)):
        if tuple(K[j] for j in p)!=K:continue
        Y=permutation(2,p)@X%P;M=msolve(X,Y)
        assert not np.any(M[n:,:n])
        sign=(-1)**sum(a>b for h,a in enumerate(p) for b in p[h+1:])
        trace=(int(np.trace(M[n:,n:]))*sign+P//2)%P-P//2
        print('physical',K,p,'trace',trace,flush=True)
if __name__=='__main__':
    if len(sys.argv)>1:case()
    else:
        for k in ['large,mid,small,zero','large,large,zero,zero','large,small,small,small','mid,mid,small,small']:
            e=os.environ.copy();e['I8_TATE_LEGS']=k
            subprocess.run([sys.executable,'-B',str(Path(__file__).resolve()),k],env=e,check=True)
