"""The complete linear external-gravitino tree currents through seven bosonic marks."""
import argparse
from functools import cache
from math import gcd,lcm
from fractions import Fraction
from B21_common import WORK,controls,record,timing,sha256,perf_counter,process_time,json
from B21_frame import geometry,base,I,Z32
from B21_hessian import Z,subsets,dual
from A0012_mixed_response import Kunit
from A0012_physical_kernels import free,pauli_templates,eye,kron
from flint import fmpq,fmpq_mat,fmpz_mat
import numpy as np

ZERO=fmpq_mat(11,32)


def flattened(M):
    return fmpq_mat(352,1,M.entries())


def shaped(M):
    return fmpq_mat(11,32,M.entries())


def apply_integer(A,den,v):
    if not v:return ZERO
    num,d=flattened(v).numer_denom()
    return shaped(fmpq_mat(A*num)/(den*d))


@cache
def flat():
    c,g,S,lo=free();I11=eye(11,dtype=np.int64,format='csr')
    K=[Kunit(i).tocsr() for i in range(11)]
    R=[S@kron(I11,gm,format='csr')@S@lo for gm in g]
    allK=fmpz_mat(np.hstack([z.toarray() for z in K]).tolist())
    return K,R,allK


def matrices(flux):
    from A0012_physical_kernels import M4,IX4
    D=pauli_templates()[0].tocsr();out={}
    for m,F in flux.items():
        if not F:continue
        den=lcm(*(int(q.q) for q in F.values()));d={}
        for k,v in F.items():
            ix=IX4[k];z=int(v*den)
            for j,w in zip(D.indices[D.indptr[ix]:D.indptr[ix+1]],D.data[D.indptr[ix]:D.indptr[ix+1]]):
                k0=int(j);d[k0]=d.get(k0,0)+z*int(w)
        data=[0]*(352**2)
        for i,z in d.items():data[i]=z
        A=fmpz_mat(352,352,data)
        assert A+A.transpose()==fmpz_mat(352,352)
        out[m]=(A,den)
    return out


def kin(k,v):
    A=flat()[0]
    y=sum((int(c)*a for c,a in zip(k,A) if c),start=0*A[0])
    return apply_integer(fmpz_mat(y.toarray().tolist()),1,v)


def inverse(k,mass,v):
    R=flat()[1]
    y=sum((int(c)*a for c,a in zip(k,R) if c),start=0*R[0])
    return apply_integer(fmpz_mat(y.toarray().tolist()),81*mass,v)


def linear_trees(bg,frame,pauli,initial,p0,maximum=127):
    # Positive-mask fields are solved in the flat gamma-trace gauge. The ungauge-fixed
    # Euler identity at every proper subset independently checks the inverse and the signs.
    B=frame.B;spin=frame.spin;omega=frame.omega;V=bg.V
    Dsig={};first={};second={};flatpsi={};current={};spun={};pulled={};full={}
    p0=tuple(map(int,p0));v0=fmpq_mat(11,32,list(map(int,initial)))
    assert not kin(p0,v0)
    bcoords={m:[(i,j,B[m][i,j]) for i in range(11) for j in range(11) if B[m][i,j]] for m in range(128)}
    largest=[];external=None
    for m in subsets(maximum):
        if m%8==0:controls()
        p=tuple(p0[i]+bg.P[m][dual[i]] for i in range(11));mass=sum(p[i]*p[dual[i]] for i in range(11))
        wave=v0 if m==0 else ZERO
        current[m]=wave
        flatpsi[m]=sum((B[s]*current[m^s] for s in subsets(m) if B[s] and current[m^s]),start=ZERO)
        for j in range(11):
            # D^j = flat-raised coordinate spin covariant derivative.
            Dsig[m,j]=p[j]*wave+sum((current[m^s]*spin[s,dual[j]].transpose() for s in subsets(m)
                        if s and (s,dual[j]) in spin and current[m^s]),start=ZERO)
            first[m,j]=sum((B[s]*Dsig[m^s,j] for s in subsets(m) if B[s] and Dsig[m^s,j]),start=ZERO)
        sr=[ZERO+ZERO for _ in range(11)]
        for s in subsets(m):
            t=m^s
            for i,j,z in bcoords[s]:
                if first[t,j]:sr[i]+=z*first[t,j]
        vec=fmpq_mat(11*352,1,[x for z in sr for x in z.entries()])
        n,ds=vec.numer_denom();R=shaped(fmpq_mat(flat()[2]*n)/ds)
        P=sum((apply_integer(*pauli[s],flatpsi[m^s]) for s in subsets(m)
               if s in pauli and flatpsi[m^s]),start=ZERO)
        spun[m]=R-P/4
        pulled[m]=sum((B[s].transpose()*spun[m^s] for s in subsets(m) if B[s] and spun[m^s]),start=ZERO)
        J=sum((V[s]*pulled[m^s] for s in subsets(m) if V[s] and pulled[m^s]),start=ZERO)
        assert not (fmpq_mat([list(p)])*J),('local SUSY longitudinal Euler coefficient',m,p)
        if m and m!=127:
            assert mass
            wave=-inverse(p,mass,J)
            response=kin(p,wave)
            assert response+J==ZERO,('full Rarita Euler equation',m)
            current[m]=wave;flatpsi[m]+=wave
            for j in range(11):
                Dsig[m,j]+=p[j]*wave;first[m,j]+=p[j]*wave
            spun[m]+=response;pulled[m]+=response
        elif m==127:
            assert not mass
            external=J
        else:
            assert not J
        if wave:largest.append((m,sum(bool(v) for v in wave.entries())))
    return current,flatpsi,external,largest


def serialized(M):
    return [[i,str(x)] for i,x in enumerate(M.entries()) if x]


def main(verify,cap):
    controls();start,cpu=perf_counter(),process_time();bg=base();prep=perf_counter();frame=geometry(bg);fg=perf_counter()
    pauli=matrices(frame.flux);flat();tt=perf_counter()
    data=json.loads((WORK/'B21-site.json').read_bytes());cases=[];times=[]
    for j in range(2):
        t=perf_counter();v=[0]*352
        for i,z in data['spin_waves'][j]:v[i]=z
        W,T,out,counts=linear_trees(bg,frame,pauli,v,data['momenta'][7+j],cap)
        cases.append(dict(leg=7+j,currents={str(m):serialized(a) for m,a in W.items() if m!=127},
                          frame_currents={str(m):serialized(a) for m,a in T.items() if m!=127},
                          amputated_eight_label_current=serialized(out) if out is not None else None,
                          nonzero_by_mask=counts))
        times.append(perf_counter()-t)
        print('leg',7+j,'nonempty',len(counts),'time',times[-1],flush=True)
    if cap==127:
        result=dict(frame_Clifford_holdouts=frame.checks,nonzero_spin_connections=len(frame.spin),nonzero_frame_fluxes=len(pauli),
                    cases=cases,scope='Each separate external gravitino and every proper subset of the seven bosons in the full stationary metric and flux background. The eight-label current is resonant and is recorded as its amputated source. Every proper current satisfies its ungauge-fixed Euler equation and exact longitudinal Ward identity.')
        print(record('fermion-trees',result,verify),flush=True)
        timing('fermion-trees',dict(background_seconds=prep-start,frame_and_flux_seconds=fg-prep,physical_kernel_seconds=tt-fg,
               per_external_spinor_seconds=times,wall_seconds=perf_counter()-start,cpu_seconds=process_time()-cpu),verify)


if __name__=='__main__':
    cli=argparse.ArgumentParser();cli.add_argument('--verify',action='store_true');cli.add_argument('--mask',type=int,default=127)
    opts=cli.parse_args();main(opts.verify,opts.mask)

