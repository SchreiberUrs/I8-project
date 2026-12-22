"""Coefficient data for the complete metric--gravitino Hessians on both one-spinor backgrounds."""
import argparse
from functools import cache
from io import BytesIO
from itertools import combinations
from struct import Struct
from types import SimpleNamespace
from B21_common import WORK,controls,record,timing,perf_counter,sha256,json
from B21_frame import base,geometry,ETA,Z,I32
from B21_fermion import ZERO
from B21_hessian import HS,dual,subsets,dualform
from B21_kernels import M4,IDX,save
from B21_mixed_inputs import matrix
from B21_spin_inputs import rows
from B21_cubic_frames import OUT as FRAMES,coordinate_waves
from B21_cartesian_check import read_chosen
from A0012_physical_kernels import free
from A0022_compiled_maxwell import all_sources
from A0022_boson_tree import indices
from flint import fmpq_mat,fmpq

OUT=WORK/'B21-metric-spin-inputs.bin.gz'
IJ=list(combinations(range(11),2));TWO=[(1<<a)|(1<<b) for a,b in IJ]
I2={b:i for i,b in enumerate(TWO)}

def rhos(F):
    rr=[{} for _ in M4]
    for mask,amp in F.items():
        for l,v in enumerate(indices(mask)):
            rest=mask^(1<<v)
            for u in range(11):
                if rest&(1<<u):continue
                f=IDX[rest|(1<<u)];j=11*u+v;z=(-1)**(l+(rest%(1<<u)).bit_count())*amp
                rr[f][j]=rr[f].get(j,0)+z
    return [[(k,v) for k,v in row.items() if v] for row in rr]

def main(verify):
    tic=perf_counter();controls();bg=base();fr=geometry(bg);W=coordinate_waves()
    site=json.loads((WORK/'B21-site.json').read_bytes());ps=site['momenta'][-2:]
    ids={384*h+m for h in range(66) for m in range(128)};x=read_chosen(FRAMES,([11]*128+[1]*256)*67,ids)
    Tb=[[[] for _ in IJ] for m in range(128)];unit=SimpleNamespace(V={m:fmpq(m==0) for m in range(128)},X=fr.X)
    for j,b in enumerate(TWO):
        for m,vals in all_sources(unit,dualform({b:fmpq(1)}),127).items():Tb[m][j]=[(I2[k],v) for k,v in vals.items() if v]
    Gamma={};gs=[fmpq_mat(g.toarray().tolist()) for g in free()[1]]
    for j,(a,b) in enumerate(IJ):Gamma[j]=gs[dual[a]]*gs[dual[b]]-ETA[a,b]*I32
    cols={};Gm={}
    for m in range(1,128):
        for mu in range(11):Gm[m,mu]=fmpq_mat(11,11,[bg.G[m][i,11*mu+j] for i in range(11) for j in range(11)])
    buf=BytesIO();sizes=[];t0=perf_counter()
    for m in range(128):
        if m%4==0:controls()
        for q in (bg.P[m],):buf.write(Struct('<11i').pack(*q))
        metric=bg.h[m] if m else ETA
        matrix(buf,[[(h,metric[a,b]) for h,(a,b) in enumerate(HS) if metric[a,b]]])
        matrix(buf,rows(fr.B[m]))
        for mu in range(11):
            C=ETA*fr.omega.get((m,mu),Z)
            GB=sum((Gm[s,mu]*fr.B[m^s] for s in subsets(m) if s and fr.B[m^s]),start=Z)
            matrix(buf,rows(C));matrix(buf,rows(GB))
        xr=[[] for _ in range(121)]
        for h in range(66):
            d,rs=x[384*h+m]
            for i,row in enumerate(rs):
                for j,val in row.items():xr[11*i+j].append((h,fmpq(val,d)))
        matrix(buf,xr);matrix(buf,Tb[m]);f=dualform(bg.F.get(m,{}));matrix(buf,rhos(f))
        matrix(buf,[[(IDX[k],v) for k,v in f.items()]])
        for l in range(2):
            w=W[l][m];matrix(buf,[[(i,v) for i,v in enumerate(w.entries()) if v]])
            ds=[]
            for j in range(11):
                d=(ps[l][j]+bg.P[m][dual[j]])*w
                for s in subsets(m):
                    if (s,dual[j]) in fr.spin and W[l][m^s]:d+=W[l][m^s]*fr.spin[s,dual[j]].transpose()
                ds.append(d.entries())
            ng=matrix(buf,[[(e,ds[e][k]) for e in range(11) if ds[e][k]] for k in range(352)])
            vv=[(w*Gamma[j].transpose()).entries() for j in range(55)]
            nc=matrix(buf,[[(j,vv[j][k]) for j in range(55) if vv[j][k]] for k in range(352)])
            sizes.append([m,l,ng,nc])
    for q in ps:buf.write(Struct('<11i').pack(*q))
    cur=json.loads((WORK/'B21-fermion-trees.json').read_bytes())['cases']
    for case in cur:matrix(buf,[[(i,fmpq(v)) for i,v in case['amputated_eight_label_current']]])
    raw=buf.getvalue();save(OUT,raw,verify)
    res=dict(raw_SHA256=sha256(raw).hexdigest(),raw_bytes=len(raw),covariant_derivative_and_gamma_action_support=sizes,
        definition='Per boson mask, the file contains the pure frame and Levi-Civita connection, all 66 metric derivatives X=E delta B, the exterior square of B in world-to-tangent slot order, rho(X) acting on the background four-form, and both coordinate spinors, their spin covariant gradients, and all 55 Clifford bivector actions. The amputated residuals of the two top one-spinor branches are retained.')
    print(record('metric-spin-inputs',res,verify),flush=True)
    timing('metric-spin-inputs',dict(shared_geometry_seconds=t0-tic,wall_seconds=perf_counter()-tic),verify)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)

