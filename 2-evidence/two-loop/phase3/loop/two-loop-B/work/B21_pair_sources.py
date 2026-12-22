"""Hilbert and form Euler sources with the two labelled physical gravitini and all bosonic subcurrents."""
import argparse
from itertools import combinations
from io import BytesIO
from B21_common import WORK,controls,record,timing,perf_counter,sha256,json
from B21_frame import base,geometry,ETA,Z32
from B21_fermion import ZERO
from B21_hessian import HS,K,dual,subsets,Z,dualform,contract
from B21_cubic_frames import coordinate_waves,OUT as FRAMES
from B21_ghost import gamma
from B21_pair_inputs import OUT as BIL
from B21_cartesian_check import read_chosen
from B21_mixed_inputs import matrix
from B21_kernels import save
from A0012_physical_kernels import M4,IX4,M3
from A0022_boson_tree import indices
from flint import fmpq,fmpq_mat

OUT=WORK/'B21-pair-sources.bin.gz';IJ=list(combinations(range(11),2))


def asmat(entry,r,c):
    d,rows=entry;v=[0]*(r*c)
    for i,row in enumerate(rows):
        for j,z in row.items():v[c*i+j]=z
    return fmpq_mat(r,c,v)/d


def inputs():
    chosen=read_chosen(BIL,[11,1,11,1]*128,set(range(512)))
    L=[{},{}];F=[{},{}]
    for m in range(128):
        for j in (0,1):
            L[j][m]=asmat(chosen[4*m+2*j],11,352)
            den,rows=chosen[4*m+2*j+1];F[j][m]={M4[i]:fmpq(z,den) for i,z in rows[0].items()}
        assert F[0][m]=={k:-v for k,v in F[1][m].items()}
    ids={384*h+t for h in range(66) for t in range(128)}
    raw=read_chosen(FRAMES,([11]*128+[1]*256)*67,ids)
    X={t:fmpq_mat(66,121,[v for h in range(66) for v in asmat(raw[384*h+t],11,11).entries()]) for t in range(128)}
    return L,F,X


def spin_blades():
    # B21_frame uses Gamma^a Gamma^b - eta^ab, multiplied by omega_ab/2 for a<b.
    from A0012_physical_kernels import free
    g=[fmpq_mat(free()[1][dual[i]].toarray().tolist()) for i in range(11)]
    from B21_frame import I32
    return fmpq_mat(55,1024,[x for a,b in IJ for x in ((g[a]*g[b]-ETA[a,b]*I32)/2).entries()])


def matter(bg,fr,ws,L,flux,X,p0,pair,limit):
    ks=subsets(limit);blade=spin_blades();zeroBlock=fmpq_mat(352,32)
    D={};stack={};LG={};nf={};Gm={}
    for m in ks:
        p=[p0[i]+bg.P[m][dual[i]] for i in range(11)]
        T=[p[i]*ws[m]+sum((ws[m^s]*fr.spin[s,dual[i]].transpose() for s in subsets(m)
                            if s and (s,dual[i]) in fr.spin and ws[m^s]),start=ZERO) for i in range(11)]
        D[m]=fmpq_mat(11,352,[z for v in T for z in v.entries()]).transpose()
        rr=L[m].entries();blocks=[fmpq_mat(11,32,rr[352*i:352*i+352]) for i in range(11)]
        LG[m]=blocks
        stack[m]=fmpq_mat(352,11,[z for a in blocks for z in a.transpose().entries()])
        nf[m]=dualform(bg.F.get(m,{}))
        for mu in range(11):
            if m:Gm[m,mu]=fmpq_mat(11,11,[bg.G[m][i,11*mu+j] for i in range(11) for j in range(11)])
    Zcov={};omegaAdj={};Qhi={};Qlo={};csrc={}
    for m in ks:
        if m%8==0:controls()
        Qhi[m]=q=[pair[i]+bg.P[m][dual[i]] for i in range(11)];Qlo[m]=[q[i] for i in dual]
        ss=subsets(m)
        a=sum((L[s]*D[m^s] for s in ss if L[s] and D[m^s]),start=Z)
        spin=sum((stack[s]*ws[m^s] for s in ss if stack[s] and ws[m^s]),start=zeroBlock)
        for s in ss:
            t=m^s
            if not L[s] or not ws[t]:continue
            vel=sum((q[j]*LG[s][j] for j in range(11) if q[j] and LG[s][j]),start=ZERO)
            if vel:a+=vel*ws[t].transpose()
        for s in ss:
            t=m^s
            if not flux[s] or not nf[t]:continue
            for mask,amp in nf[t].items():
                for ix,j in enumerate(indices(mask)):
                    rest=mask^(1<<j)
                    for i in range(11):
                        if not rest&(1<<i):
                            v=flux[s].get(rest|(1<<i),0)
                            if v:a[i,j]+=(-1)**(ix+(rest%(1<<i)).bit_count())*v*amp
        Zcov[m]=a
        ar=spin.entries();bb=blade*fmpq_mat(11,1024,ar).transpose()
        for mu in range(11):
            h=Z+Z
            for z,(i,j) in enumerate(IJ):
                h[i,j]=bb[z,dual[mu]]/2;h[j,i]=-h[i,j]
            omegaAdj[m,mu]=ETA*h
        # The test field carries momentum -q. Its flat-raised components are duals of lower-coordinate source slots.
        cf=dualform(contract([-z for z in q],flux[m]));csrc[m]=[cf.get(b,0) for b in M3]
    ED={};Dg={};Ug={};Dadj={}
    for m in ks:
        if m%8==0:controls()
        for mu in range(11):
            ed=sum((fr.E[s].transpose()*omegaAdj[m^s,mu] for s in subsets(m)
                    if fr.E[s] and omegaAdj[m^s,mu]),start=Z);ED[m,mu]=ed
            dg=sum((ED[s,mu]*fr.B[m^s].transpose() for s in subsets(m) if ED[s,mu] and fr.B[m^s]),start=Z)
            Dg[m,mu]=dg
            Ug[m,mu]=sum((bg.inv[s].transpose()*Dg[m^s,mu] for s in subsets(m) if bg.inv[s] and Dg[m^s,mu]),start=Z)
            Zcov[m]-=Qlo[m][mu]*omegaAdj[m,mu]
            for s in subsets(m):
                if (s,mu) in fr.omega and omegaAdj[m^s,mu]:
                    c=(ETA*fr.omega[s,mu]).transpose();v=omegaAdj[m^s,mu]
                    Zcov[m]+=c*v-v*c
        Dadj[m]=fmpq_mat(121,1,Zcov[m].entries())
    hsrc={}
    for m in ks:
        if m%8==0:controls()
        vec=sum((X[s]*Dadj[m^s] for s in subsets(m) if X[s] and Dadj[m^s]),start=fmpq_mat(66,1)).entries()
        metric=Z+Z;q=Qlo[m];col=fmpq_mat(11,1,q)
        for mu in range(11):
            u=Ug[m,mu]
            if u:
                metric-=q[mu]*u/2;left=u*col;right=col.transpose()*u
                for i in range(11):metric[i,mu]-=left[i,0]/2;metric[mu,i]+=right[0,i]/2
            metric-=sum((Ug[s,mu]*Gm[m^s,mu].transpose() for s in subsets(m)
                         if m^s and Ug[s,mu] and Gm[m^s,mu]),start=Z)
        hsrc[m]=[z+metric[i,j]+(metric[j,i] if i!=j else 0) for z,(i,j) in zip(vec,HS)]
    return {m:hsrc[m]+csrc[m] for m in ks}


def main(verify,limit):
    controls();tic=perf_counter();bg=base();fr=geometry(bg);W=coordinate_waves();L,F,X=inputs();t0=perf_counter()
    site=json.loads((WORK/'B21-site.json').read_bytes());p=site['momenta'][-2:];pair=list(map(sum,zip(*p)))
    res=[];clocks=[]
    for j in (0,1):
        t=perf_counter();a=matter(bg,fr,W[1-j],L[j],F[j],X,p[1-j],pair,limit);res.append(a)
        clocks.append(perf_counter()-t);print('matter order',j,'wall',clocks[-1],flush=True)
    proper=[m for m in subsets(limit) if m!=127]
    for m in proper:
        assert res[0][m]==[-v for v in res[1][m]],(m,[(i,str(x),str(y)) for i,(x,y) in enumerate(zip(res[0][m],res[1][m])) if x!=-y][:4])
    if limit!=127:
        print('proper antisymmetry masks',len(proper));return
    buf=BytesIO();counts=[]
    for m in range(128):
        v=res[0][m] if m!=127 else [0]*231
        counts.append([m,sum(bool(x) for x in v[:66]),sum(bool(x) for x in v[66:])])
        matrix(buf,[[(i,fmpq(z)) for i,z in enumerate(v) if z]])
    raw=buf.getvalue();save(OUT,raw,verify)
    result=dict(ordered_source_payload_SHA256=sha256(raw).hexdigest(),gravity_and_form_nonzeros=counts,
        full_Grassmann_order_checks=len(proper)*231,
        definition='Pairs of separately stationary physical gravitini generate the coefficient of their two independent odd parameters in the bosonic CJS Euler derivatives. The action variation uses the complete Pauli four-form covector and the densitized RS principal operator. Vary the frame by X=B^-1 delta B, integrate derivatives of the world spinor frame by parts on both matter Euler equations, and vary omega=eta E(dB+Gamma B), retaining its entire Levi-Civita variation. The external test mode carries the opposite total momentum. All 127 proper pairs agree with the negative of the reversed Grassmann order. The nine-label zero-momentum vacuum root is excluded.')
    print(record('pair-sources',result,verify),flush=True)
    timing('pair-sources',dict(input_seconds=t0-tic,per_order_seconds=clocks,wall_seconds=perf_counter()-tic),verify)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');p.add_argument('--mask',type=int,default=127)
    v=p.parse_args();main(v.verify,v.mask)
