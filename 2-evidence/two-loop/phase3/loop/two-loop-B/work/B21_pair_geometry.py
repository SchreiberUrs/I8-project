"""All Maxwell/CS and mixed Pauli form Hessian coefficients on the solved two-spinor perturbiner."""
import argparse
from collections import defaultdict
from io import BytesIO
from struct import Struct
from B21_common import WORK,controls,record,timing,perf_counter,sha256,json
from B21_hessian import base,HS,BITS,dual,subsets,metric_column,Z
from B21_frame import ETA
from B21_pair_flux import OUT as SIGMA
from B21_pair_solve import OUT as TREES
from B21_cartesian_check import read_chosen
from B21_mixed_inputs import matrix
from B21_kernels import C4,dual_blade,save
from A0012_physical_kernels import M3,M4,IX3,IX4,FULL
from A0022_boson_tree import deriv,dualform,trace,op,lith,accum,signs
from A0022_compiled_maxwell import all_sources
from flint import fmpq

OUT=WORK/'B21-pair-form-inputs.bin.gz'

def R_data(U):
    return {m:(trace(A)/2,op(A) if A else None) for m,A in U.items()}

def apply(R,F,m):
    val={}
    for s in subsets(m):
        if (v:=F[m^s]):
            t,r=R[s]
            if t:accum(val,v,t)
            if r:accum(val,lith(r,v),-1)
    return val

def raw(verify):
    tic=perf_counter();bg=base();site=json.loads((WORK/'B21-site.json').read_bytes());ps=site['momenta']
    pair=[ps[7][dual[i]]+ps[8][dual[i]] for i in range(11)]
    tree=read_chosen(TREES,[1]*256,{2*m for m in range(128)});H={};F={};mom={};U=bg.inv
    for m in range(128):
        den,rr=tree[2*m];v=rr[0];h=Z+Z;c={};p=tuple(pair[i]+bg.P[m][i] for i in range(11))
        for j,z in v.items():
            if j<66:
                a,b=HS[j];h[a,b]=fmpq(z,den);h[b,a]=h[a,b]
            else:c[BITS[j-66]]=fmpq(z,den)
        H[m]=h;F[m]=deriv(p,c);mom[m]=p
    UH={m:sum((U[s]*H[m^s] for s in subsets(m) if U[s] and H[m^s]),start=Z) for m in range(128)}
    dU={m:-sum((UH[s]*U[m^s] for s in subsets(m) if UH[s] and U[m^s]),start=Z) for m in range(128)}
    R=R_data(UH);geometry=[[[] for i in range(330)] for m in range(128)]
    F0={m:bg.F.get(m,{}) for m in range(128)};J={};Jp={m:{} for m in range(128)}
    for m in range(128):
        val={}
        for s in subsets(m):
            if m^s and bg.V[s]:accum(val,bg.up[m^s],bg.V[s])
        J[m]=val
    for m in range(128):
        if F[m]:
            for s,v in all_sources(bg,F[m],127^m).items():accum(Jp[m|s],v)
    for m in range(128):accum(Jp[m],apply(R,J,m))
    t0=perf_counter()
    # Independent form-density symmetry, and its action on the two physical field strengths.
    Jtest={m:{} for m in range(128)}
    inputs={m:dualform(F0[m]) for m in range(128)}
    opp=[dual_blade(z,C4) for z in C4]
    for j,b in enumerate(M4):
        if j%16==0:controls()
        full=all_sources(bg,{b:fmpq(1)},127);jj,sj=opp[j]
        for m in range(128):
            for k,z in apply(R,full,m).items():
                ii,si=opp[IX4[k]];geometry[m][ii].append((jj,si*sj*z))
    for m in range(128):
        data={(i,j):q for i,row in enumerate(geometry[m]) for j,q in row}
        assert all(data.get((j,i),0)==q for (i,j),q in data.items())
        for s in subsets(m):
            vv=inputs[m^s]
            if not vv:continue
            vj={IX4[k]:w for k,w in vv.items()}
            for i,row in enumerate(geometry[s]):
                val=sum((z*vj[j] for j,z in row if j in vj),fmpq(0))
                if val:Jtest[m][M4[i]]=Jtest[m].get(M4[i],0)+val
        assert dualform({k:v for k,v in Jtest[m].items() if v})==apply(R,J,m),m
    t1=perf_counter()
    sig=read_chosen(SIGMA,[1]*(66*128),set(range(66*128)));mixed=[[] for m in range(128)]
    conformal=[{} for m in range(128)]
    gg={0:ETA,**{m:bg.h[m] for m in range(1,128)}}
    for j,(a,b) in enumerate(HS):
        if j%4==0:controls()
        e=metric_column(j);r=R_data({m:U[m]*e for m in range(128)});dr=R_data({m:dU[m]*e for m in range(128)})
        pure=[apply(r,J,m) for m in range(128)];paired={}
        for m in range(128):
            z=apply(r,Jp,m);accum(z,apply(dr,J,m));paired[m]=z.copy()
            d,v=sig[128*j+m];accum(z,dualform({M4[i]:fmpq(q,d) for i,q in v[0].items()}),-1)
            mixed[m].append([(IX4[k],v) for k,v in z.items()])
        for m in range(128):
            for s in subsets(m):
                if gg[s][a,b]:accum(conformal[m],paired[m^s],gg[s][a,b])
                if H[s][a,b]:accum(conformal[m],pure[m^s],H[s][a,b])
    for m in range(128):
        assert conformal[m]=={k:3*v/2 for k,v in Jp[m].items()},m
    t2=perf_counter();buf=BytesIO();counts=[]
    for m in range(128):
        controls();nd=matrix(buf,geometry[m]);cs=0
        for j in range(11):
            ell=1<<dual[j];out=[[] for _ in range(165)]
            for z,v in F[m].items():
                if z&ell:continue
                w=z|ell
                for col,c in enumerate(M3):
                    if c&w:continue
                    u=FULL^(w|c)
                    out[IX3[u]].append((col,signs(u,w|c)*signs(z,ell|c)*signs(ell,c)*v))
            cs+=matrix(buf,out)
        nm=matrix(buf,mixed[m]);buf.write(Struct('<11i').pack(*mom[m]));counts.append([m,nd,cs,nm])
    data=buf.getvalue();save(OUT,data,verify)
    res=dict(raw_SHA256=sha256(data).hexdigest(),paired_Maxwell_CS_mixed_flux_nonzeros=counts,
             Weyl_flux_vector_checks=128*330,arbitrary_pair_density_symmetry_checks=128*330*329//2,
             definition='The second-order Grassmann coefficient of the Maxwell map is its metric variation by the stationary paired graviton. The CS mark uses d of the stationary paired form. The CH mark adds the paired first variation of V F^up and the complete explicit metric derivative of the paired Pauli four-form covector, with the Euler sign from integration by parts. The full Maxwell density is symmetric and its action on the physical background reproduces the independent metric variation. Under local H=g, the combined Maxwell test gives (3/2) delta(V F^up) at every mask.')
    print(record('pair-form-inputs',res,verify),flush=True)
    timing('pair-form-inputs',dict(prepare_seconds=t0-tic,paired_density_seconds=t1-t0,mixed_flux_seconds=t2-t1,wall_seconds=perf_counter()-tic),verify)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');raw(p.parse_args().verify)
