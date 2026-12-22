"""Symmetric vielbein, spin connection and Pauli flux on the full seven-boson perturbiner."""
from functools import cache
from itertools import combinations
from types import SimpleNamespace
from B21_common import controls
from B21_hessian import base,subsets,eta,dual,Z
from A0022_boson_tree import op,lith,accum,dualform
from A0012_physical_kernels import free
from flint import fmpq,fmpq_mat, fmpz_mat
import numpy as np

I=fmpq_mat(np.eye(11,dtype=int).tolist());ETA=fmpq_mat(eta.tolist())
Z32=fmpq_mat(32,32);I32=fmpq_mat(np.eye(32,dtype=int).tolist())


def geometry(bg):
    controls()
    B={0:I};E={0:I};X={};omega={};spin={};Gam={}
    g=[fmpq_mat(free()[1][dual[i]].toarray().tolist()) for i in range(11)]
    blades={(a,b):g[a]*g[b]-ETA[a,b]*I32 for a,b in combinations(range(11),2)}
    for m in range(128):
        if not m:continue
        B[m]=(bg.inv[m]*ETA-sum((B[s]*B[m^s] for s in subsets(m) if s and s!=m),start=Z))/2
        E[m]=-sum((E[m^s]*B[s] for s in subsets(m) if s),start=Z)
        X[m]=op(sum((s.bit_count()*B[s]*E[m^s] for s in subsets(m) if s),start=Z))
        assert sum((B[s]*ETA*B[m^s].transpose() for s in subsets(m)),start=Z)==bg.inv[m]
        assert ETA*B[m]==B[m].transpose()*ETA
    for m in range(1,128):
        gg=bg.G[m]
        for mu in range(11):
            Gam[m,mu]=fmpq_mat(11,11,[gg[i,11*mu+j] for i in range(11) for j in range(11)])
    # Cache Gamma B and its partial derivative before multiplying by the inverse frame E.
    left={}
    for m in range(128):
        for mu in range(11):
            left[m,mu]=bg.P[m][mu]*B[m]+sum((Gam[s,mu]*B[m^s] for s in subsets(m) if s),start=Z)
            u=ETA*sum((E[s]*left[m^s,mu] for s in subsets(m)),start=Z)
            assert u+u.transpose()==Z,(m,mu)
            if u:
                omega[m,mu]=u
                spin[m,mu]=sum((u[a,b]*blades[a,b] for a,b in blades if u[a,b]),start=Z32)/2
    def curved(m,rho):
        return sum((B[m][rho,i]*g[i] for i in range(11) if B[m][rho,i]),start=Z32)
    gam={(m,r):curved(m,r) for m in range(128) for r in range(11)}
    checks=0
    for m in (1,2,4,17,23,33,62,64,93,96,106,125,127):
        for mu,rho in ((0,0),(1,7),(4,9),(6,1),(9,4),(10,10)):
            u=bg.P[m][mu]*gam[m,rho]
            for s in subsets(m):
                t=m^s
                if (s,mu) in spin:
                    a=spin[s,mu];q=gam[t,rho];u+=a*q-q*a
                if s:
                    gg=Gam[s,mu];u+=sum((gg[rho,j]*gam[t,j] for j in range(11) if gg[rho,j]),start=Z32)
            assert not u,(m,mu,rho);checks+=1
    # Raise all four external field-strength indices with the flat metric first.
    # B on each of these indices then converts them into tangent-frame components.
    Fflat={m:dualform(bg.F[m]) for m in range(1,128) if bg.F[m]}
    flux={m:{} for m in range(128)}
    for f,F in Fflat.items():
        rest=127^f;v={0:F}
        for m in subsets(rest):
            if m:
                out={}
                for s in subsets(m):
                    if s and v[m^s]:accum(out,lith(X[s],v[m^s]))
                v[m]={key:q/m.bit_count() for key,q in out.items() if q}
            accum(flux[f|m],v[m])
    return SimpleNamespace(B=B,E=E,X=X,spin=spin,omega=omega,flux=flux,checks=checks)


if __name__=='__main__':
    from time import perf_counter
    t=perf_counter();bg=base();print('background',perf_counter()-t,flush=True);g=geometry(bg)
    print('spin geometry',len(g.spin),'flux',sum(bool(z) for z in g.flux.values()),g.checks,perf_counter()-t)

