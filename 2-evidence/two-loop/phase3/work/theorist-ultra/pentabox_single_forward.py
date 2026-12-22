"""Conserving one-leg recoil, spin transport and interpolation of the exceptional 1|4 cut."""
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from time import perf_counter
import sys
import numpy as np

from pentabox_tree_pair import Generic, bases, compact_cut, inv, partial_pairs, project, routed, tree_tensors

ROOT=Path(__file__).resolve().parent


def transport(w,q,k):
    """z null and orthogonal to q,k,u,v. q moves by z and an external k absorbs it."""
    p=w.p
    frame=w.lam[next(i for i,K in enumerate(w.k) if np.array_equal(K,k))]
    z=w.vect(np.outer(frame,[2,w.rng.randrange(1,p)])%p)
    a,A=w.pair(6)
    z=(z-a*(int(q@z)*inv(q@a,p)%p))%p
    n=k*inv(k@q,p)%p
    T=(np.outer(z,n)-np.outer(n,z))%p
    D=w.slash(z)@w.slash(n)%p*inv(2,p)%p
    assert not np.any(T@T%p) and not np.any(D@D%p)
    assert np.array_equal(T@q%p,z)
    return z,T,D


def mixed_pairs(w,L,R,cut,ref,vec,spin,spin_inv):
    p=w.p
    pr=[w.projector(ref,q)@v.T%p for q,v in zip(cut,vec)]
    q=[w.slash(v) for v in cut]
    M=np.zeros((len(L),len(R)),dtype=np.int64)
    for idx,(gR,FR) in enumerate(R):
        g=project(gR,pr,p)
        dual=[]
        for h in range(3):
            i,j=[n for n in range(3) if n!=h]
            f=((q[j]@spin_inv[j]%p)@FR[h]%p)@(spin[i]@q[i]%p)%p
            dual.append(np.tensordot(pr[h],f,axes=1)%p)
        for i,(gL,FL) in enumerate(L):
            z=int(np.sum(gL*g)%p)
            for h in range(3):
                z+=int(np.sum(FL[h]*dual[h].transpose(0,2,1))%p)*inv(2,p)
            M[i,idx]=z%p
    return M


def interpolate(xs,vs,p):
    a=np.array(vs,dtype=np.int64)
    coeff=[a[0].copy()]
    for j in range(1,len(xs)):
        scale=np.array([inv(b-a,p) for a,b in zip(xs,xs[j:])]).reshape([-1]+[1]*(a.ndim-1))
        a=(a[1:]-a[:-1])*scale%p
        coeff.append(a[0].copy())
    return coeff


def eval_newton(xs,coeff,t,p):
    v=0
    for x,c in reversed(list(zip(xs,coeff))):
        v=(v*(t-x)+c)%p
    return v


def derivative_zero(xs,co,p):
    v=0
    d=0
    for x,c in reversed(list(zip(xs,co))):
        d=(v-x*d)%p
        v=(c-x*v)%p
    return v,d


class Single:
    def __init__(self,p,seed,plus=(0,1)):
        self.w=w=Generic(p,seed)
        self.S=(0,)
        self.plus=plus
        self.e={i:w.u if i in plus else w.v for i in range(5)}
        self.cut=q=compact_cut(w,self.S)
        self.ref=w.reference([[v] for v in q])
        small=(0,5,6,7)
        self.big=B=(1,2,3,4,5,6,7)
        kl={0:w.k[0],**{i+5:v for i,v in enumerate(q)}}
        self.kr=k={**{i:w.k[i] for i in B if i<5},**{i+5:(-v)%p for i,v in enumerate(q)}}
        a,b,self.KL=bases(small,kl,p)
        L=tree_tensors(w,small,kl,self.e,False,a+b)
        self.L,self.L2=L[:len(a)],L[len(a):]
        self.z,self.T,self.D=transport(w,q[0],w.k[1])
        self.I=np.eye(32,dtype=np.int64)
        self.channels=[]
        # Each internal split separating shifted legs 1 and 5 has exactly one description containing 1.
        for h in range(1,len(B)-2):
            for sub in combinations([i for i in B if i not in (1,5)],h):
                K=(k[1]+sum(k[i] for i in sub))%p
                a=int(K@K%p)
                b=int(2*(K@self.z)%p)
                assert a or b
                if b:
                    self.channels.append((a,b))
        assert sum(a==0 for a,b in self.channels)==1

    def at(self,t):
        w=self.w;p=w.p
        k=dict(self.kr)
        # small q is mapped to q+t*z for the right state, whose outgoing momentum is negative.
        k[1]=(k[1]+t*self.z)%p
        k[5]=(k[5]-t*self.z)%p
        a,b,K=bases(self.big,k,p)
        R=tree_tensors(w,self.big,k,self.e,True,a+b)
        vec=[(w.unit+t*self.T)%p,w.unit,w.unit]
        spin=[(self.I+t*self.D)%p,self.I,self.I]
        sinv=[(self.I-t*self.D)%p,self.I,self.I]
        A=mixed_pairs(w,self.L,R[:len(a)],self.cut,self.ref,vec,spin,sinv)
        B=mixed_pairs(w,self.L2,R[len(a):],self.cut,self.ref,vec,spin,sinv)
        return np.concatenate((A.ravel(),B.ravel())),K

    def denom(self,t):
        p=self.w.p
        total=1
        for a,b in self.channels:
            total=total*((a+t*b)%p)%p
        return total

    def run(self):
        p=self.w.p
        # Each SYM tree has <=5 derivative powers, including fermionic propagator numerators.
        # One moving cut state adds <=1. All varying propagators are simple linear polynomials.
        degree=len(self.channels)+6
        xs=[];ys=[];K0=bases(self.big,self.kr,p)[2]
        for t in range(1,p):
            if (ROOT/'STOP').exists():
                raise SystemExit('STOP')
            den=self.denom(t)
            if not den:
                continue
            amp,_=self.at(t)
            xs.append(t);ys.append(amp*den%p)
            if len(xs)>=degree+4:
                break
        coeff=interpolate(xs[:degree+1],ys[:degree+1],p)
        for t,y in zip(xs[degree+1:],ys[degree+1:]):
            assert np.array_equal(y,eval_newton(xs,coeff,t,p))
        v,d=derivative_zero(xs,coeff,p)
        assert not np.any(v),v
        D=1
        for a,b in self.channels:
            D=D*(a or b)%p
        sew=d*inv(D,p)%p
        A,B=np.split(sew,2)
        A=A.reshape(1,-1);B=B.reshape(1,-1)
        gravity=int(np.sum(A*((self.KL@B%p)@K0.T%p))%p)
        true,counts,part=routed(self.w,self.S,self.cut,self.plus)
        return dict(prime=p,plus=self.plus,denominator_degree=len(self.channels),bound=degree,stations=xs,
                    nonzero_partials=np.count_nonzero(sew).item() if isinstance(np.count_nonzero(sew),np.generic) else int(np.count_nonzero(sew)),
                    physical=gravity,routed=true,ratio=gravity*inv(true,p)%p,counts=counts,topologies=part,
                    numerator_coefficients_sha256=sha256(np.array(coeff).tobytes()).hexdigest())

if __name__=='__main__':
    p=int(sys.argv[1]) if len(sys.argv)>1 and sys.argv[1].isdigit() else 65537
    seed=int(sys.argv[2]) if len(sys.argv)>2 and sys.argv[2].isdigit() else 51
    probe=Single(p,seed)
    result=probe.run()
    print(result,flush=True)
    if '--save' in sys.argv:
        result.update(seed=seed,inputs={s:sha256((ROOT/s).read_bytes()).hexdigest() for s in
            ('pentabox_single_forward.py','pentabox_tree_pair.py','pentabox_tendim.py')})
        (ROOT/f'pentabox-single-{p}-{seed}.json').write_text(json.dumps(result,indent=2)+'\n')

