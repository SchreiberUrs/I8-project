"""Projected Clifford/Wick inverse on finite lifts; no use of a continued Fierz."""
from pathlib import Path
from hashlib import sha256
from fractions import Fraction as F
from itertools import product,combinations
import numpy as np
import json
from physical_gravitino_cut import G,SIG

def rho(n,v):
    # Left multiplication by a Euclidean Clifford generator on the exterior basis.
    out=np.zeros((2**n,2**n),dtype=np.int64)
    for j in range(2**n):
        out[j^(1<<v),j]=(-1)**((j&((1<<v)-1)).bit_count())
    return out

def checklift(k,t):
    m=k+t
    n=11+m
    c=64*2**m
    sig=list(SIG)+[1]*m
    z2=np.diag([1,-1])
    x2=np.array([[0,1],[1,0]])
    E=np.eye(c,dtype=np.int64)
    gen=[np.kron(np.kron(g,z2),np.eye(2**m,dtype=np.int64)) for g in G]
    gen += [np.kron(np.kron(np.eye(32,dtype=np.int64),x2),rho(m,j)) for j in range(m)]
    V=np.kron(np.eye(32,dtype=np.int64),np.kron(z2,np.eye(2**m,dtype=np.int64)))
    # The physical-equivalent sign of the oriented barred product depends on the frame.
    barvol=E
    for g in gen[:11]: barvol=barvol@g
    assert np.array_equal(barvol,V) or np.array_equal(barvol,-V)
    P=(E+V)//2
    assert np.trace(P)//(2**m)==32 and np.array_equal(P@P,P)
    # Integer test includes nonbarred momentum. Hermitian phases/charge form
    # are stripped by invertible row operations, as in A0005_free.
    p=[1,1,0,0,0,0,0,0,0,0,0]+[1]*k+[0]*t
    ps=sum(v*v*s for v,s in zip(p,sig))
    K=sum((s*v*g for v,s,g in zip(p,sig,gen)),0*E)
    assert np.array_equal(K@K,ps*E)
    for j,g in enumerate(gen):
        assert np.array_equal(P@g,g@(P if j<11 else E-P))
    # Dirac/Wick delta in a reconnected bilinear, with different open words at each end.
    X=P@gen[2]@gen[4];Y=gen[8]@P
    assert np.array_equal(X@K@K@Y,ps*X@Y)
    term=P@K@(E-P)@K@P
    assert np.array_equal(term,k*P)
    # Check K_RS G_RS y = T y for arbitrary deterministic test columns without
    # assembling the O(n^2 c^2) large full matrix. The proof covers all columns.
    y=(np.arange(n*c,dtype=np.int64).reshape(n,c)%7)-3
    def proj(v):
        d=sum(s*pj*x for pj,s,x in zip(p,sig,v))
        return np.array([ps*x-pj*d for pj,x in zip(p,v)])
    H=[ps*g-pj*K for g,pj in zip(gen,p)]
    def hh(v):
        h=sum(s*(g@a) for g,a,s in zip(H,v,sig))
        return np.array([g@h for g in H])
    def slashvec(v): return np.array([K@z for z in v])
    def inv(v): return (n-2)*ps*proj(slashvec(v))-hh(slashvec(v))
    def kin(v): return slashvec(ps*proj(v)-hh(v))
    # kin is ps^2 times the projected RS kinetic symbol, inv is
    # (n-2)*ps^3 times its inverse. proj is ps times T.
    assert np.array_equal(kin(inv(y)),(n-2)*ps**4*proj(y))
    assert np.array_equal(inv(kin(y)),(n-2)*ps**4*proj(y))
    # Two spin circuits carry the regular module dimension twice. Insert a
    # common auxiliary flavour n_f and specialize it to 1/2^m, once per circuit.
    one=F(1,2**m)*int(np.trace(X.T@X))
    twoc=F(1,2**m)**2*int(np.trace(X.T@X))*int(np.trace(P))
    assert one==32 and twoc==32*32
    return dict(momentum_extra=k,tangent_only=t,spin_dim=c,spin_flavour=str(F(1,2**m)),
                ordinary_closed_trace=str(one),two_circuits=str(twoc),p2=ps,
                mixed_projected_kinetic_coefficient=k)
def main():
    print(json.dumps(dict(script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                           lifts=[checklift(k,t) for k,t in [(1,0),(1,1),(0,2)]]),indent=2))
if __name__=='__main__':
    main()
