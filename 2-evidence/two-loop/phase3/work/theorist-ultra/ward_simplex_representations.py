"""Finite-field Fourier-rank test of the two-fixed nine-leg Gram operator on O(5) highest weights."""
import json,sys,os,math
from pathlib import Path
from itertools import combinations
from time import monotonic
import numpy as np
if os.environ.get('I8_FLINT_PATH'):sys.path.insert(0,os.environ['I8_FLINT_PATH'])
from flint import nmod_mat
ROOT=Path(__file__).resolve().parent
def flags(n,p,seed,w):
    rng=np.random.default_rng(seed);base=np.array([[pow(w,j,p) for j in range(6)],[pow(w,2*j,p) for j in range(6)]],np.int64)
    out=[]
    for j in range(n):
        v=base.copy()
        for k in range(7):
            while True:
                q=rng.integers(0,p,6);q[-1]=(-sum(q[:-1]))%p;h=int(q@q)%p
                if h:break
            v=(v-2*((v@q)*pow(h,-1,p)%p)[:,None]*q)%p
        assert not np.any(v@v.T%p) and not np.any(v.sum(axis=1)%p);out.append(v)
    return np.stack(out)
def calc(a,b,p,extra=12,flavours=8):
    d=(2*a+3)*(2*b+1)*(a-b+1)*(a+b+2)//6;N=min(d,(d+5)//6+extra)
    root=next(x for x in range(2,p) if pow(x,3,p)==p-1 and pow(x,2,p)!=1)
    left=flags(N,p,3317,root);right=flags(N,p,5713,root)
    # Over the sixth roots, ranks of the six compressed cyclic-character blocks add.
    P=np.array([pow(x,a-b,p) for x in range(p)],np.int64);Q=np.array([pow(x,b,p) for x in range(p)],np.int64)
    z=np.zeros((2,6,N,N),np.int64);inv6=pow(6,-1,p)
    for shift in range(6):
        g=np.roll(right,shift,axis=2);out=np.zeros((2,N,N),np.int64)
        for mask in range(63):
            S=[i for i in range(6) if not mask>>i&1];s=len(S)
            h=-g.copy();h[:,:,S]+=2*(g[:,:,S]-((g[:,:,S].sum(axis=2)*pow(s,-1,p))%p)[:,:,None]);h%=p
            v00=left[:,0]@h[:,0].T%p
            if b:
                v01=left[:,0]@h[:,1].T%p;v10=left[:,1]@h[:,0].T%p;v11=left[:,1]@h[:,1].T%p
                wedge=(v00*v11-v01*v10)%p
            else:wedge=np.zeros_like(v00)
            tmp=(P[v00]*Q[wedge]%p)*pow(s*inv6%p,flavours,p)
            out[0]+=tmp;out[1]+=(-1)**mask.bit_count()*tmp
        z[:,shift]=out%p
    ans=[]
    for t in z:
        rr=[]
        for j in range(6):
            v=sum(x*pow(root,(-j*k)%6,p) for k,x in enumerate(t))%p
            rr.append(int(nmod_mat(v.tolist(),p).rank()))
        ans.append(rr)
    return {'weight':[a,b],'dimension':d,'tests_per_character':N,'ranks_even_odd_twist':ans,'total_ranks':[sum(q) for q in ans]}
def run(lo,hi,p,save):
    f=ROOT/('ward-simplex-irreps-'+str(p)+'.json');old=json.loads(f.read_bytes()) if f.exists() else {};st=monotonic()
    for a in range(lo,hi+1):
        for b in range(a+1):
            k=str([a,b])
            if k in old and '--replace' not in sys.argv:continue
            v=calc(a,b,p);old[k]=v
            if save:f.write_text(json.dumps(old,indent=2)+'\n',encoding='ascii')
            print(a,b,v['total_ranks'],v['dimension'],'seconds',round(monotonic()-st,1),flush=True)
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),'--save' in sys.argv)


