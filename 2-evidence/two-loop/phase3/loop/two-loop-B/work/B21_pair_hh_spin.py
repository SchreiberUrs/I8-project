"""Einstein-sector paired HH: second metric derivative of the kinetic action of both fixed coordinate gravitini."""
import argparse
from io import BytesIO
import os,subprocess
from functools import cache
from B21_common import WORK,controls,record,timing,perf_counter,sha256,json
from B21_frame import base,geometry,ETA,I,Z32
from B21_hessian import HS,Z,dual,subsets,metric_column,trace
from B21_fermion import ZERO
from B21_cubic_frames import coordinate_waves,OUT as FRAMES
from B21_metric_spin_inputs import OUT as METRIC_INPUT
from B21_metric_spin import OPEN as SH
from B21_pair_inputs import OUT as BIL
from B21_pair_sources import asmat,spin_blades,OUT as SRC,IJ
from B21_cartesian_check import read_chosen
from B21_mixed import CSC,IN,payload
from B21_spin import OPEN as RS
from B21_kernels import save
from B21_mixed_inputs import matrix
from B21_spin_inputs import rows
from B19_scratch import scratch
from flint import fmpq,fmpq_mat

DL=WORK/'B21-paired-kinetic-variation.bin.gz'
OUT=WORK/'B21-paired-HH-spin.bin.gz'

def native(verify):
    controls();tic=perf_counter()
    with scratch('check-native-') as tmp:
        env={**os.environ,'TEMP':str(tmp),'TMP':str(tmp)};exe=tmp/'KineticVariation.exe';out=tmp/'out.gz'
        files=['B21Mixed.cs','B21Sew.cs','B21Spin.cs','B21MetricSpin.cs','B21PairKineticVariation.cs']
        subprocess.run([CSC,'/nologo','/optimize+','/platform:x64','/r:System.Numerics.dll','/main:B21PairKineticVariation','/out:'+str(exe),
                        *(WORK/f for f in files)],env=env,cwd=WORK,check=True)
        subprocess.run([exe,IN,METRIC_INPUT,RS,BIL,out],env=env,cwd=WORK,check=True)
        h,n=payload(out)
        if verify or DL.exists():assert payload(DL)==(h,n)
        else:out.replace(DL)
    print(record('paired-kinetic-variation',dict(decoded_sha256=h,decoded_bytes=n,
        definition='All first variations of the eleven densitized coordinate Rarita principal matrices applied to the first fixed gravitino, on the five purely metric background labels. The density and all three frame slots are differentiated.'),verify),flush=True)
    timing('paired-kinetic-variation',dict(wall_seconds=perf_counter()-tic),verify)

def split(mat):
    v=mat.entries()
    blocks=[fmpq_mat(11,32,v[352*i:352*(i+1)]) for i in range(11)]
    return blocks,fmpq_mat(11,352,[x for i in range(11) for j in range(11) for x in v[352*j+32*i:352*j+32*i+32]])

def column(entry,h,n=352):
    d,rs=entry
    return fmpq_mat(11,32,[r.get(h,0) for r in rs])/d

def fold(a):
    return [a[i,j]+(a[j,i] if i!=j else 0) for i,j in HS]

def frames_adjoint(F,B,E,U,cap):
    # B^2=U eta. This transpose Sylvester solve returns the gradient of <F,E delta B> with respect to g.
    T={};lt={};Zt={}
    for m in range(cap):
        ss=subsets(m);a=sum((E[s].transpose()*F[m^s] for s in ss if E[s] and F[m^s]),start=Z)
        a-=sum((B[s].transpose()*Zt[m^s]+Zt[m^s]*B[s].transpose() for s in ss if s and B[s] and Zt[m^s]),start=Z)
        Zt[m]=a/2
        lt[m]=-sum((U[s]*Zt[m^s]*ETA for s in ss if U[s] and Zt[m^s]),start=Z)
        T[m]=sum((lt[s]*U[m^s] for s in ss if lt[s] and U[m^s]),start=Z)
    return T

def prepare():
    bg=base();fr=geometry(bg);W=coordinate_waves();site=json.loads((WORK/'B21-site.json').read_bytes());ps=site['momenta'][-2:]
    xs=read_chosen(FRAMES,([11]*128+[1]*256)*67,{384*i+m for i in range(66) for m in range(32)})
    lx=read_chosen(BIL,[11,1,11,1]*128,{4*m for m in range(32)})
    dl=read_chosen(DL,[352]*(32*11),set(range(32*11)))
    jr=read_chosen(SH,[352]*(256*12),{12*(2*m+1) for m in range(32)})
    src=read_chosen(SRC,[1]*128,set(range(32)))
    source={m:[fmpq(src[m][1][0].get(i,0),src[m][0]) for i in range(66)] for m in range(32)}
    L={m:asmat(lx[4*m],11,352) for m in range(32)}
    G={(m,mu):(fmpq_mat(11,11,[bg.G[m][i,11*mu+j] for i in range(11) for j in range(11)]) if m else Z)
       for m in range(32) for mu in range(11)}
    return bg,fr,W,ps,xs,L,dl,jr,source,G

def variation(data,h):
    bg,fr,W,ps,xs,L0,dl,jr,source,G0=data;aug=h is not None;cap=64 if aug else 32
    B={m:fr.B[m] for m in range(32)};E={m:fr.E[m] for m in range(32)};U={m:bg.inv[m] for m in range(32)}
    om={(m,mu):fr.omega.get((m,mu),Z) for m in range(32) for mu in range(11)};G=G0.copy();L=L0.copy()
    spin={(m,mu):fr.spin.get((m,mu),Z32) for m in range(32) for mu in range(11)}
    J={m:ZERO for m in range(32)};sb=spin_blades_cached();bb=sb.entries();bl=[fmpq_mat(32,32,bb[1024*i:1024*(i+1)]) for i in range(55)]
    if aug:
        gb_series={}
        H=metric_column(h);X={m:asmat(xs[384*h+m],11,11) for m in range(32)}
        for m in range(32):
            ss=subsets(m);n=m+32
            U[n]=-sum((U[s]*H*U[m^s] for s in ss if U[s] and U[m^s]),start=Z)
            B[n]=sum((B[s]*X[m^s] for s in ss if B[s] and X[m^s]),start=Z)
            E[n]=-sum((X[s]*E[m^s] for s in ss if X[s] and E[m^s]),start=Z)
            L[n]=fmpq_mat(11,352,[x for mu in range(11) for x in column(dl[11*m+mu],h).entries()])
            J[n]=column(jr[12*(2*m+1)],h)
            for mu in range(11):
                G[n,mu]=-sum((U[s]*H*G0[m^s,mu] for s in ss if U[s] and G0[m^s,mu]),start=Z)
                c=bg.P[m][mu]*X[m]
                for s in ss:
                    a=ETA*om[s,mu];t=X[m^s]
                    if a and t:c+=a*t-t*a
                gb=sum((G0[s,mu]*B[m^s] for s in ss if G0[s,mu] and B[m^s]),start=Z)
                # B^t H Gamma_mu B includes contributions from every nonoverlapping pure submask.
                gb_series[m,mu]=gb
                c=ETA*c-sum((B[s].transpose()*H*gb_series[m^s,mu] for s in ss if B[s] and gb_series[m^s,mu]),start=Z)
                assert not c+c.transpose()
                om[n,mu]=c;spin[n,mu]=sum((c[a,b]*bl[k] for k,(a,b) in enumerate(IJ) if c[a,b]),start=Z32)
    P=[tuple(ps[0][dual[i]]+ps[1][dual[i]]+bg.P[m%32][i] for i in range(11)) for m in range(cap)]
    Lwide={};Lstack={};Dcol={};Dwide={};omegaAdj={};omega2={};AD={};Ug={};BO={};metric={};direct_slope={}
    for m in range(cap):
        ss=subsets(m);ws=W[1][m] if m<32 else ZERO
        ds=[(ps[1][j]+bg.P[m%32][dual[j]])*ws+sum((W[1][m^s]*spin[s,dual[j]].transpose() for s in ss
             if m^s<32 and W[1][m^s] and spin[s,dual[j]]),start=ZERO) for j in range(11)]
        dd=fmpq_mat(11,352,[v for a in ds for v in a.entries()])
        Dcol[m]=dd.transpose();Dwide[m]=split(dd)[1]
        ll,Lwide[m]=split(L[m]);Lstack[m]=fmpq_mat(352,11,[x for a in ll for x in a.transpose().entries()])
        z=sum((L[s]*Dcol[m^s]+Lwide[s]*Dwide[m^s].transpose() for s in ss if L[s]),start=Z)
        r=sum((J[s]*W[0][m^s].transpose() for s in ss if m^s<32 and J[s] and W[0][m^s]),start=Z)
        z+=r-trace(r)*I
        t=sum((Lstack[s]*W[1][m^s] for s in ss if m^s<32 and W[1][m^s] and L[s]),start=fmpq_mat(352,32))
        bb=sb*fmpq_mat(11,1024,t.entries()).transpose()
        for mu in range(11):
            o=Z+Z
            for i,(a,b) in enumerate(IJ):o[a,b]=bb[i,dual[mu]]/2;o[b,a]=-o[a,b]
            omega2[m,mu]=o;omegaAdj[m,mu]=ETA*o;z-=P[m][mu]*omegaAdj[m,mu]
            for s in ss:
                a=om[s,mu];x=omegaAdj[m^s,mu]
                if a and x:
                    c=(ETA*a).transpose();z+=c*x-x*c
            BO[m,mu]=sum((B[s]*omega2[m^s,mu] for s in ss if B[s] and omega2[m^s,mu]),start=Z)
            Ug[m,mu]=sum((BO[s,mu]*B[m^s].transpose() for s in ss if BO[s,mu] and B[m^s]),start=Z)
            assert not Ug[m,mu]+Ug[m,mu].transpose()
        AD[m]=z
        a=Z+Z;dslo=[Z+Z for t in range(11)]
        for mu in range(11):
            u=Ug[m,mu];p=P[m]
            for t in range(11):
                for i in range(11):
                    c=u[i,t]
                    if c:dslo[t][i,mu]+=c;a[i,mu]-=p[t]*c
            a-=sum((Ug[s,mu]*G[m^s,mu].transpose() for s in ss if Ug[s,mu] and G[m^s,mu]),start=Z)
        metric[m]=a;direct_slope[m]=dslo
    zm=frames_adjoint(AD,B,E,U,cap);grad={m:fold(metric[m]+zm[m]) for m in range(cap)}
    slopes={}
    for t in range(11):
        mat=frames_adjoint({m:omegaAdj[m,t] for m in range(cap)},B,E,U,cap)
        for m in range(cap):slopes[m,t]=fold(direct_slope[m][t]+mat[m])
    return grad,slopes

@cache
def spin_blades_cached():return spin_blades()

def main(verify,columns):
    tic=perf_counter();controls();d=prepare();bg,fr,W,ps,x,L,dl,jr,source,G=d
    p0=perf_counter();g,s=variation(d,None)
    for m in range(32):assert g[m]==source[m],('independent unintegrated RS stress',m,[(i,str(z-y)) for i,(z,y) in enumerate(zip(g[m],source[m])) if z!=y][:3])
    mats={(m,j):fmpq_mat(66,66) for m in range(32) for j in range(12)}
    for h in columns:
        controls();v,vs=variation(d,h)
        for m in range(32):
            for i,c in enumerate(v[32+m]):mats[m,0][i,h]=c
            for j in range(11):
                for i,c in enumerate(vs[32+m,j]):mats[m,j+1][i,h]=c
        if (h+1)%8==0 or len(columns)<66:print('paired spin HH metric column',h,'elapsed',round(perf_counter()-tic,2),flush=True)
    if len(columns)<66:return
    buf=BytesIO();counts=[];Gm={m:(ETA if m==0 else bg.h[m]) for m in range(32)}
    for m in range(32):
        p=[ps[0][dual[i]]+ps[1][dual[i]]+bg.P[m][i] for i in range(11)]
        for j in range(11):
            a=mats[m,j+1];mats[m,j+1]=a.transpose()-a
        a=mats[m,0];lhs=a-a.transpose();rhs=sum((p[j]*mats[m,j+1] for j in range(11)),start=fmpq_mat(66,66))
        assert lhs==rhs,('RS momentum reverse',m,[(i,str(x),str(y)) for i,(x,y) in enumerate(zip(lhs.entries(),rhs.entries())) if x!=y][:4])
        counts.append([matrix(buf,rows(mats[m,j])) for j in range(12)])
    for m in range(32):
        v=fmpq_mat(66,1)
        for s in subsets(m):
            t=m^s;gvec=fmpq_mat(66,1,[Gm[t][i,j] for i,j in HS])
            p=bg.P[t];a=mats[s,0]+sum((p[j]*mats[s,j+1] for j in range(11) if p[j]),start=fmpq_mat(66,66))
            v+=a*gvec
        want=[3*q for q in source[m]];assert v.entries()==want,('RS second Weyl',m,[(i,str(x),str(y)) for i,(x,y) in enumerate(zip(v.entries(),want)) if x!=y][:4])
    raw=buf.getvalue();save(OUT,raw,verify)
    res=dict(raw_SHA256=sha256(raw).hexdigest(),nonzeros_by_subset_and_momentum=counts,independent_first_stress_components=32*66,
        second_Weyl_components=32*66,symbolic_reversed_matrix_entries=32*66**2,
        definition='The two external form waves occur on opposite outer HC marks. On all 32 inner pure-gravity masks the explicit paired-spinor HH operator is the metric second derivative of W0-transpose D_RS W1. A formal constant metric probe differentiates the Euler source; differentiating the coefficient of the local metric gradient gives the antisymmetric eleven linear symbols. Adjoint Sylvester solves differentiate the symmetric vielbein without evaluating every second frame derivative separately. The twice-differentiated action obeys all reversed-momentum identities and the conformal variation of the first stress is three times that stress.')
    print(record('paired-HH-spin',res,verify),flush=True);timing('paired-HH-spin',dict(preparation_seconds=p0-tic,wall_seconds=perf_counter()-tic),verify)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('phase',choices=['kinetic','spin']);p.add_argument('--columns',default='all');p.add_argument('--verify',action='store_true')
    a=p.parse_args()
    if a.phase=='kinetic':native(a.verify)
    else:main(a.verify,list(range(66)) if a.columns=='all' else list(map(int,a.columns.split(','))))
