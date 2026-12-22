"""The pure Einstein contribution at order psi_7 psi_8 and the complete central paired-metric Hessian."""
import argparse
from copy import copy
from io import BytesIO
import os,subprocess
from struct import Struct
from B21_common import WORK,controls,record,timing,perf_counter,sha256,json
from B21_hessian import base,HS,K,Z,subsets,metric_column,dual,trace,all_sources
from B21_frame import ETA,I
from B21_pair_solve import OUT as PAIR
from B21_pair_sources import OUT as SRC
from B21_pair_hh_spin import OUT as SPIN,fold
from B21_cartesian_check import read_chosen
from B21_mixed_inputs import matrix
from B21_spin_inputs import rows
from B21_kernels import save
from B21_mixed import CSC,IN,payload
from B19_scratch import scratch
from A0012_physical_kernels import M3,IX3
from flint import fmpq

PREP=WORK/'B21-paired-Einstein-inputs.bin.gz';OUT=WORK/'B21-paired-HH.bin.gz'

def fork(bg):
    out=copy(bg)
    for name,a in vars(bg).items():
        if isinstance(a,dict):setattr(out,name,a.copy())
    out.ext_cache={};return out

def background():
    bg=fork(base());ps=json.loads((WORK/'B21-site.json').read_bytes())['momenta']
    pair=[ps[7][dual[i]]+ps[8][dual[i]] for i in range(11)]
    bg.n=6;bg.P=bg.P[:32]+[tuple(x+y for x,y in zip(bg.P[t],pair)) for t in range(32)]
    tree=read_chosen(PAIR,[1]*256,{2*m for m in range(32)})
    rr={0:Z}
    for m in range(1,32):rr[m],_=bg.source(m);assert not rr[m] and not bg.F[m]
    for m in range(32):
        n=32+m;d,row=tree[2*m];h=Z+Z
        for j,(a,b) in enumerate(HS):h[a,b]=h[b,a]=fmpq(row[0].get(j,0),d)
        bg.h[n]=h;bg.c[n]={};bg.refresh(n);rr[n],_=bg.source(n)
    return bg,rr

def density(bg,rr,limit):
    t={};c={};out={}
    for m in subsets(limit):
        ss=subsets(m);a=sum((rr[s]*bg.inv[m^s] for s in ss if rr[s] and bg.inv[m^s]),start=Z)
        t[m]=a-trace(a)*I/2
        c[m]=-sum((bg.inv[s]*t[m^s] for s in ss if bg.inv[s] and t[m^s]),start=Z)
        out[m]=sum((bg.V[s]*c[m^s] for s in ss if bg.V[s] and c[m^s]),start=Z)
        assert out[m]==out[m].transpose()
    return out

def probe(bg,rr,H,k,mask=31):
    ext=fork(bg);ext.n=7;ext.P=bg.P+[tuple(x+y for x,y in zip(p,k)) for p in bg.P];r=rr.copy()
    for m in subsets(mask|32):
        n=m|64;ext.h[n]=Z if m else H;ext.c[n]={};ext.refresh(n);r[n],_=ext.source(n)
    return density(ext,r,mask|96)

def prepare(verify):
    controls();tic=perf_counter();bg,rr=background();ev=density(bg,rr,63);src=read_chosen(SRC,[1]*128,set(range(32)))
    for m in range(32):
        d,row=src[m];assert fold(ev[32+m])==[-fmpq(row[0].get(j,0),d) for j in range(66)],('complete sourced Einstein equation',m)
    buf=BytesIO();gram=[[[] for j in range(165)] for m in range(64)]
    for j,b in enumerate(M3):
        if j%20==0:controls()
        for m,v in all_sources(bg,{b:fmpq(1)},63).items():
            for bit,q in v.items():gram[m][IX3[bit]].append((j,q))
    for a in gram:matrix(buf,a)
    for m in range(64):matrix(buf,rows(bg.G[m]) if m else [[] for i in range(11)])
    out=[[[] for i in range(66)] for m in range(32)];t0=perf_counter()
    for j in range(66):
        controls();x=probe(bg,rr,metric_column(j),K)
        for m in range(32):
            for i,q in enumerate(fold(x[96+m])):
                if q:out[m][i].append((j,q))
        if (j+1)%11==0:print('paired Einstein probe',j+1,'seconds',round(perf_counter()-t0,2),flush=True)
    for m,a in enumerate(out):matrix(buf,a);buf.write(Struct('<11i').pack(*bg.P[32+m]))
    raw=buf.getvalue();save(PREP,raw,verify)
    print(record('paired-Einstein-inputs',dict(decoded_sha256=sha256(raw).hexdigest(),decoded_bytes=len(raw),
        exact_sourced_Einstein_coordinates=32*66,definition='The metric perturbiner uses the solved stationary two-fermion metric as a sixth nilpotent source and all five external gravitons. Both exterior form waves are reserved on the two mixed outer vertices. No form background contributes to the central metric Hessian at this distribution. Full off-shell Einstein density and both inverse metric variations are retained. The background Euler density cancels the independently derived RS stress in every component.'),verify),flush=True)
    timing('paired-Einstein-inputs',dict(geometry_seconds=t0-tic,wall_seconds=perf_counter()-tic),verify)

def assemble(verify):
    controls();tic=perf_counter()
    with scratch('check-native-') as tmp:
        env={**os.environ,'TEMP':str(tmp),'TMP':str(tmp)};exe=tmp/'PairEinstein.exe';out=tmp/'out.gz';st=tmp/'stats.txt'
        fs=['B21Mixed.cs','B21Sew.cs','B21Boson.cs','B21PairEinstein.cs']
        subprocess.run([CSC,'/nologo','/optimize+','/platform:x64','/r:System.Numerics.dll','/main:B21PairEinstein','/out:'+str(exe),
                        *(WORK/f for f in fs)],env=env,cwd=WORK,check=True)
        subprocess.run([exe,IN,PREP,SPIN,out,st],env=env,cwd=WORK,check=True)
        h,n=payload(out);nn=[list(map(int,l.split())) for l in st.read_bytes().splitlines()]
        if verify or OUT.exists():assert payload(OUT)==(h,n)
        else:out.replace(OUT)
    z=dict(decoded_sha256=h,uncompressed_bytes=n,coefficient_density=nn,nonzero_constants_linears_quadratics=[sum(v[i] for v in nn) for i in (1,2,3)],
           definition='The complete central two-spinor HH Hessian at every admissible three-mark allocation. The densitized Einstein principal and Levi-Civita subprincipal are evaluated on the paired metric background, its constant is taken from true off-shell Euler differentiation, and the full independent explicit RS bilinear adds its constant and eleven slopes. All polynomial coefficients are checked against reversed variational routing.')
    print(record('paired-HH',z,verify),z['nonzero_constants_linears_quadratics'],flush=True);timing('paired-HH',dict(wall_seconds=perf_counter()-tic),verify)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('phase',choices=['prepare','assemble']);p.add_argument('--verify',action='store_true')
    a=p.parse_args();(prepare if a.phase=='prepare' else assemble)(a.verify)

