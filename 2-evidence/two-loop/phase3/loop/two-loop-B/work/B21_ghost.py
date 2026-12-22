"""The two interacting Faddeev-Popov diagonal Hessians on the complete seven-boson background."""
import argparse
from functools import cache
from io import BytesIO
from B21_common import WORK,controls,record,timing,perf_counter,sha256,json
from B21_frame import base,geometry,ETA,I32,Z32
from B21_hessian import dual,subsets,dualform
from B21_mixed_inputs import matrix
from B21_spin_inputs import rows
from B21_kernels import save
from A0012_unmarked_sunset import gamma4
from A0012_physical_kernels import free
from flint import fmpq,fmpq_mat

OUT=WORK/'B21-ghost-operators-cjs.bin.gz'


@cache
def gamma(mask):
    return fmpq_mat(gamma4(mask).toarray().tolist())


def clifford(f):
    return sum((z*gamma(b) for b,z in f.items() if z),start=Z32)


def trim(f,a):
    return {b^(1<<a):(-1)**((b% (1<<a)).bit_count())*v for b,v in f.items() if b&(1<<a)}


def sparse(A):
    return [[i,str(v)] for i,v in enumerate(A.entries()) if v]


def main(verify):
    controls();tic=perf_counter();bg=base();fr=geometry(bg);gs=[fmpq_mat(x.toarray().tolist()) for x in free()[1]]
    buf=BytesIO();t=perf_counter();T={};S={};fluxpart={};fp=[];vectors=[];dc=0
    for m in range(128):
        F=fr.flux[m];flat=clifford(F)
        for a in range(11):
            # This is the upper tangent component of the CJS gravitino supersymmetry generator.
            T[m,a]=(3*clifford(trim(F,a))-gs[dual[a]]*flat)/12
        assert sum((gs[a]*T[m,a] for a in range(11)),start=Z32)==flat/12
    for m in range(128):
        if m%8==0:controls()
        f=Z32+Z32
        for v in range(11):
            z=sum((fr.E[s][v,a]*T[m^s,a] for s in subsets(m) for a in range(11)
                         if fr.E[s][v,a] and T[m^s,a]),start=Z32)
            fluxpart[m,v]=z;S[m,v]=z+fr.spin.get((m,dual[v]),Z32);f+=gs[v]*S[m,v]
        # Output is flat gamma trace of the world Rarita field, without a metric density.
        if m.bit_count()==1:
            assert f==clifford(dualform(bg.F[m]))/12
        gm=fmpq_mat(352,32,[q for v in range(11) for q in S[m,v].entries()])
        ng=matrix(buf,rows(gm));nf=matrix(buf,rows(f));fp.append([m,ng,nf])
        h=bg.h[m] if m else ETA;p=list(bg.P[m])
        tr=sum((h[i,dual[i]] for i in range(11)),fmpq(0))
        assert all(sum(p[dual[i]]*h[i,j] for i in range(11))==p[j]*tr/2 for j in range(11))
        principal=ETA*h
        slopes=[]
        for a in range(11):
            # Coefficient of upper k[a] in the flat-raised diffeomorphism ghost Euler operator.
            slopes.append(fmpq_mat(11,11,[p[a]*principal[i,j]+p[j]*principal[i,a]-p[dual[i]]*h[j,a]
                          for i in range(11) for j in range(11)]))
        sizes=[matrix(buf,rows(z)) for z in [principal,*slopes]]
        for k in ([1,2,-1,3,2,0,1,3,4,-2,1],[0,-2,2,1,-1,2,1,2,0,-1,2]):
            kl=[k[dual[i]] for i in range(11)];ql=[x+y for x,y in zip(kl,p)];k2=sum(x*y for x,y in zip(kl,k))
            expected=k2*principal+sum((k[i]*slopes[i] for i in range(11)),start=fmpq_mat(11,11))
            for i in range(11):
                for j in range(11):
                    mu=dual[i]
                    raw=sum(ql[dual[b]]*(p[j]*h[mu,b]+kl[mu]*h[b,j]+kl[b]*h[mu,j]) for b in range(11))
                    raw-=ql[mu]*(p[j]*tr/2+sum(k[b]*h[b,j] for b in range(11)))
                    assert expected[i,j]==raw,(m,i,j)
                    dc+=1
        vectors.append([m,*sizes])
    raw=buf.getvalue();save(OUT,raw,verify)
    res=dict(payload_SHA256=sha256(raw).hexdigest(),susy_generator_and_flat_gamma_trace=fp,vector_kinetic_and_eleven_slopes=vectors,
       direct_diffeomorphism_Euler_component_checks=dc,spinor_trace_singleton_checks=7,
       definition='Per boson mask the binary archive gives the full 352 by 32 nonderivative CJS gravitino supersymmetry generator, its 32 by 32 fixed flat gamma trace (the bare flux contribution is +Gamma(F)/12 in the physical Rarita-Euler sign convention), the 11 by 11 coefficient of k^2 in the diffeomorphism ghost and all eleven linear slopes. The spinor ghost has free slash(k) and the vector ghost has free k^2 I. The positive-mask spinor principal correction vanishes with the flat gauge choice. On bosonic backgrounds the two interacting diagonal ghost species do not mix. Three-form gauge transformations are abelian; their Lorenz-gauge tower is triangular with free diagonal.')
    print(record('ghost-operators-cjs',res,verify),fp[-1],vectors[-1],flush=True)
    timing('ghost-operators-cjs',dict(background_and_frame_seconds=t-tic,wall_seconds=perf_counter()-tic),verify)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)
