"""Complete ordinary numerator at a generic routed point of the largest
plane tomography histogram, H C^4 psi^4. The mixed physical long path is
shared by the RS and SUSY FP short bubbles. This times the numerator only.
"""
from A0012_actual_fp_period import fm,rawN,slash,pmat,free,vec,exterior,M3,csr_matrix,perf_counter,zm,zmul,zpair,zt,add,scale
from A0012_integer_jets import rawCS,dC,pauli_templates,csr,BASE
from A0012_quartic_endpoint import c4metric
from scipy.sparse import vstack
from random import Random
from statistics import median
import numpy as np
import json
def mix(spin):
    _,fi,a,b,w=pauli_templates()
    h=np.zeros(352,dtype=np.int64)
    for i,v in spin.items():h[i]=v
    return csr(fi,b,h[a]*w,(330,352))
def capsule():
    rng=Random(606913);typ='CSSHCSSCC';pol=[]
    for t in typ:
        if t=='C':pol.append({int(m):rng.choice((-2,-1,1,2)) for m in rng.sample(list(M3),7)})
        elif t=='S':pol.append({i:rng.choice((-2,-1,1,2)) for i in rng.sample(range(352),8)})
        else:pol.append(None)
    ps=[]
    for i in range(8):
        h=tuple(rng.randrange(-2,3) for _ in range(4));v=tuple(rng.randrange(-2,3) for _ in range(5))
        ps.append(h+(sum(a*b for a,b in zip((1,2,3,5,1),v)),)+v+(0,))
    ps.append(scale(-1,add(*ps)))
    q=tuple(rng.randrange(-3,4) for _ in range(11));k=tuple(rng.randrange(-2,3) for _ in range(11))
    from flint import fmpz_mat
    assert fmpz_mat(ps[:-1]).rank()==8
    return typ,ps,pol,q,k
def pmod(A,p):
    A=A.copy();A.data%=p;A.eliminate_zeros();return A
def long(typ,ps,pol,q,prime=None):
    base=free()[0];M=base if prime else zm(base);st=False;p=q
    for h,v,t in zip(ps,pol,typ):
        u=add(p,h)
        if t=='S':
            if st:J=dC(scale(-1,u)).T@mix(v)
            else:J=(dC(p).T@mix(v)).T
            st=not st
        elif t=='H':
            assert not st
            # The conformal metric insertion varies sqrt(g) g^{-4} by 3/2;
            # retain 2 times the insertion and the outgoing momentum sign.
            J=-3*dC(u).T@c4metric()@dC(p)
        else:
            assert not st
            J=rawCS(v,p,h)
        K=rawN(u) if st else base
        if prime:M=pmod(pmod(K,prime)@pmod(pmod(J,prime)@M,prime),prime)
        else:M=zmul(zm(K),zmul(zm(J),M))
        p=u
    assert not st and p==q
    return M
def bubble(q,k,kind):
    l=add(q,scale(-1,k));T=pmat if kind=='RS' else fm
    N=rawN if kind=='RS' else slash;X=N(k);Y=N(l)
    L=[];R=[]
    for m in M3:
        V=T(exterior(vec(q),{m:1}))
        L.append((V@X).reshape((1,-1)))
        R.append((V@Y).T.tocsr().reshape((1,-1)))
    A=vstack(L,format='csr');B=vstack(R,format='csr')
    assert int(abs(A.data).max())*int(abs(B.data).max())*A.shape[1]<2**62
    return (A@B.T).tocsr()
def run():
    typ,ps,pol,q,k=capsule();t=perf_counter();L=long(typ,ps,pol,q);lt=perf_counter()-t;out={}
    p=65537;t=perf_counter();lp=long(typ,ps,pol,q,p)
    rebuilt=sum((pmod(x,p)*pow(BASE,i,p) for i,x in enumerate(L) if x is not None),csr_matrix(lp.shape,dtype=np.int64))
    assert not pmod(rebuilt-lp,p).nnz
    test=perf_counter()-t
    for knd in ['RS','FP']:
        t=perf_counter();b=bubble(q,k,knd);z=zpair(L,zm(b));elapsed=perf_counter()-t
        assert z and z%p==int(lp.multiply(pmod(b,p)).sum())%p
        out[knd]=dict(sewn=str(z),mod65537=z%p,bubble_and_contraction_seconds=elapsed,
            long_plus_bubble_seconds=lt+elapsed,bubble_entries=b.nnz)
    return dict(external_species=typ,external_momenta=ps,rank=8,q=q,k=k,physical_long_seconds=lt,
       independent_modular_long_seconds=test,parts=out,
       scope='one labelled E=12 physical long word, full two short tensors, RS and commuting FP respectively. Off-shell plane action tomography inputs. The conformal H Hessian is doubled; couplings stripped. This is one routed loop-momentum numerator sample, before normal-Wick Taylor and projective integration.')
if __name__=='__main__':print(json.dumps(run(),indent=2))

