"""Direct full Hessians vs ordered fibre integration, CJS and reference systems."""
from fractions import Fraction as F
from time import process_time
import numpy as np
from cjs_aux import write_result
from fibre_determinant import Fiber,pauli
from check_finite import detmod,spin_E,total_squared

def full_matrices(M,N,T,xx=None,up=None,uu=None):
    # Odd order (X,Y); even order (u,V,H). Matrices need not be symmetric in M,N.
    m,n,k=len(M),len(N),len(T)
    z=lambda a,b:np.zeros((a,b),dtype=np.int64)
    if xx is None: xx=z(m,m)
    if up is None: up=z(n,k)
    if uu is None: uu=z(n,n)
    odd=np.block([[xx,-M.T],[M,z(m,m)]])
    even=np.block([[uu,N.T,up],[N,z(n,n),z(n,k)],[up.T,z(k,n),T]])
    assert np.array_equal(odd,-odd.T) and np.array_equal(even,even.T)
    return odd,even

def J2(blocks,mod,p,**kw):
    odd,even=full_matrices(*blocks,**kw)
    signed=detmod(odd,mod,p)*pow(detmod(even,mod,p),-1,mod)*(-1)**len(blocks[1])%mod
    factored=total_squared([detmod(m,mod,p) for m in blocks],mod)
    assert signed==factored
    return signed

def main():
    tick=process_time()
    p=1009
    ff=Fiber()
    ref=J2(ff.blocks,p,p)
    K=ff.x[55:].T@pauli((0,1,7,8))@ff.x[55:]
    # The exact residual source from check_finite, plus the whole induced mixed matrix.
    q=np.zeros(32,dtype=np.int64);q[0]=1
    kres=np.zeros(352,dtype=np.int64);kres[32+4]=1
    assert not np.any(ff.e@kres) and not np.any(ff.c[:,55:]@kres)
    up=[]
    for k in ff.u:
        v=np.zeros_like(q);v[k]=1
        out=(spin_E(q+v)-spin_E(q-v))@kres
        assert not np.any(out%2)
        up.append(ff.h.T@(out//2))
    up=np.array(up)
    assert np.any(K) and np.any(up)
    ratio=J2(ff.blocks,p,p,xx=K,up=up)*pow(ref,-1,p)%p
    assert ratio==1
    # Same full + factorized determinant code, reference toy a(x)=1+x+x^2:
    # its squared Gaussian factor is 1/a. A constant odd 10D doublet plus
    # nonzero off-diagonal couplings supplies the known unchanged sector.
    one=np.eye(1,dtype=np.int64)
    eye=np.eye(5,dtype=np.int64)
    XX=np.arange(25,dtype=np.int64).reshape(5,5)
    XX=XX-XX.T
    toy=[]
    for a in (1,3,7):
        base=J2((eye,one,one),p,p)
        observed=J2((eye,one,a*one),p,p,xx=XX,up=3*one,uu=2*one)*pow(base,-1,p)%p
        assert observed==pow(a,-1,p)
        toy.append([a,observed])
    data=dict(prime=p,full_CJS_squared_J_ratio=ratio,
              physical_Pauli_changed=int(np.count_nonzero(K)),
              residual_source_cross_entries=int(np.count_nonzero(up)),
              control_a_and_squared_J_ratio=toy,cpu_seconds=process_time()-tick)
    write_result("full-hessian-control.json",data)
    print(data)
if __name__=="__main__":
    main()
