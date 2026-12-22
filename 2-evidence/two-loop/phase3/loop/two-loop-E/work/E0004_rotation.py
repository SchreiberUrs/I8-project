"""Construct the missing fourth-theta Killing-rotation wave and verify its ambient descent.
On any restricted spinor space lambda=sum z_i v_i, theta=sum eps_i v_i,
q0 and the ambient Koszul homotopy restrict exactly. The formulas define
polynomials on the full spinor space; tests use unrestricted polynomial
z_i and every exterior coefficient on the recorded rational subspaces.
"""
from functools import lru_cache
from itertools import combinations
from math import prod
from random import Random
import json
from E0003_sewn import flint
from E0003_contact import AX,PAIRS,SIG,blade,pairing


def clean(f): return {m:v for m,v in f.items() if v}
def mul(f,c): return clean({m:v*c for m,v in f.items()})
def quotient(f,c): return clean({m:v/c for m,v in f.items()})
def plus(*items):
    out={}
    for f in items:
        for m,v in f.items(): out[m]=out.get(m,0)+v
    return clean(out)
def wedge(l,r):
    out={}
    for m,x in l.items():
        for n,y in r.items():
            if m&n: continue
            sign=(-1)**sum((n&((1<<i)-1)).bit_count() for i in range(m.bit_length()) if m>>i&1)
            out[m|n]=out.get(m|n,0)+sign*x*y
    return clean(out)


def test(seed,n,plane):
    rng=Random(seed)
    dirs=[[rng.randrange(-2,3) for _ in range(32)] for _ in range(n)]
    ring=flint.fmpq_mpoly_ctx.get(tuple("z"+str(i) for i in range(n)))
    z=ring.gens()
    @lru_cache(None)
    def coeff(i,inds,j): return pairing(dirs[i],blade(inds,dirs[j]))
    @lru_cache(None)
    def bil(inds,kind):
        if len(set(inds))!=len(inds): return {}
        if kind=="lt":
            return clean({1<<j:sum(coeff(i,inds,j)*z[i] for i in range(n)) for j in range(n)})
        if kind=="ll":
            return clean({0:sum(coeff(i,inds,j)*z[i]*z[j] for i in range(n) for j in range(n))})
        return clean({(1<<i)|(1<<j):ring.constant(coeff(i,inds,j)-coeff(j,inds,i))
                      for i,j in combinations(range(n),2)})
    def q(f):
        out={}
        for m,v in f.items():
            for i in range(n):
                if m>>i&1:
                    sign=(-1)**(m&((1<<i)-1)).bit_count()
                    idx=m^(1<<i)
                    out[idx]=out.get(idx,0)+sign*z[i]*v
        return clean(out)
    def h(f,degree):
        out={}
        for m,v in f.items():
            for i in range(n):
                if not m>>i&1:
                    sign=(-1)**(m&((1<<i)-1)).bit_count()
                    idx=m|(1<<i)
                    out[idx]=out.get(idx,0)+sign*v.derivative(i)/degree
        return clean(out)
    f=[bil((i,),"ll") for i in AX]
    Y=[bil((i,),"lt") for i in AX]
    ml=lambda a,b:mul(bil((a,b),"ll"),SIG[a]*SIG[b])
    mY=lambda a,b:mul(bil((a,b),"lt"),SIG[a]*SIG[b])
    T=lambda inds:bil(inds,"tt")
    U={}
    a0,a1=plane
    rot={(a0,a1):1,(a1,a0):-1}
    for j in AX:
        U[j]=plus(*(mul(T((j,a,b)),4*v) for (a,b),v in rot.items()))
    dPsi={a:{} for a in AX}
    dF={(a,i):{} for a in AX for i in AX}
    for (a,j),v in rot.items():
        # xi is differentiated with its lower index; F uses xi^j.
        form=plus(*(mul(wedge(ml(i,k),T((i,k,j))),-2*v) for i,k in PAIRS),
                  mul(wedge(f[j],T(())),-10*v))
        dPsi[a]=plus(dPsi[a],form)
        for i in AX: dF[a,i]=plus(dF[a,i],mul(mY(i,j),16*SIG[j]*v))
    for a in AX:
        assert q(dPsi[a])==plus(*(wedge(f[i],dF[a,i]) for i in AX))
    # rho = 8 Gamma^bc theta A_bc. The ordered gamma product allows repetitions.
    def mixed_rho(i,a):
        if i==a: return {}
        out={}
        for j in range(n):
            vec=blade((i,a),blade((a0,a1),dirs[j]))
            out[1<<j]=16*SIG[i]*SIG[a]*sum(pairing(dirs[k],vec)*z[k] for k in range(n))
        return clean(out)
    E,A_tensor,G,F3={},{},{},{}
    for a in AX:
        for i in AX:
            v=plus(dF[a,i],mul(dF[i,a],-1),mul(mixed_rho(i,a),-1))
            assert not q(v)
            A_tensor[a,i]=v
            E[a,i]=mul(h(v,2),-1)
            assert q(E[a,i])==mul(v,-1)
    for i in AX:
        G[i]=plus(*(wedge(ml(i,j),U[j]) for j in AX),
                  mul(dPsi[i],-1),*(wedge(Y[a],dF[a,i]) for a in AX))
        assert q(G[i])==plus(*(wedge(f[a],A_tensor[a,i]) for a in AX))
        closed=plus(G[i],*(wedge(f[a],E[a,i]) for a in AX))
        assert not q(closed)
        F3[i]=h(closed,4)
        assert q(F3[i])==closed
        # Thus d_i Psi + qF_i=M_ij U^j + f^a E_ai.
    for i in AX:
        for a in AX: assert E[i,a]==mul(E[a,i],-1)
    W=plus(*(wedge(Y[a],dPsi[a]) for a in AX),*(wedge(f[i],F3[i]) for i in AX))
    assert not q(W)
    Psi4=h(W,6)
    assert Psi4 and q(Psi4)==W
    return dict(seed=seed,spin_subspace=n,rotation=plane,all_commuting_subspace_coefficients=True,
                f_constraint_used_in_first_identity=False,
                vector_correction_three_theta_components=sum(len(v) for v in F3.values()),
                wave_four_theta_components=len(Psi4),syzygy_satisfied=True,
                regular_U="16*(xi^a+(theta Gamma^aij theta) A_ij/4)")


if __name__=="__main__":
    print(json.dumps([test(912,5,(0,10)),test(417,6,(5,10))],indent=2))
