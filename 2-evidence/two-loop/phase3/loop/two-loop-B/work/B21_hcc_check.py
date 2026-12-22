"""Independent metric insertions, both Weyl identities, full matrix traces and the three A22 HCC censuses."""
import argparse,gzip,os,subprocess
from fractions import Fraction as F
from functools import cache
from B21_common import WORK,TRACK,AW,controls,record,timing,perf_counter,sha256,json
from B21_hessian import HS,base,subsets,metric_column,Z,dual
from B21_frame import ETA
from B21_hcc import DIR,SAMPLES,MS,path,binary
from B21_cartesian_check import read_chosen
from B21_pair_hh_einstein import fork
from B21_pair_solve import OUT as PAIR
from B21_kernels import EYE,free,dC
from B21_compiled_site import source,RULES
from B21_mixed import CSC
from B19_scratch import scratch
from A0022_boson_tree import dualform
from A0022_compiled_maxwell import all_sources
from A0012_physical_kernels import M4,IX4
from flint import fmpq,fmpz_mat

def read(s):return json.loads((WORK/('B21-'+s+'.json')).read_bytes())
def endpoints():
    src=(WORK/'B21FreeSpectrum.cs').read_text(encoding='utf-8-sig')
    start=src.index('        using(var outp=new StreamWriter(args[0]))')
    src=src[:start]+'''        var cc=Cubic(0,1,1);
        using(var outp=new StreamWriter(args[0]))for(int m=0;m<128;m++)if(cc[384|m]!=0 && cc[127^m]!=0)outp.WriteLine(m);
    }
}
'''
    out=[]
    with scratch('check-native-') as tmp:
        e=tmp/'Inventory.cs';e.write_text(src,encoding='utf8');data=tmp/'choices.txt';data.write_bytes(gzip.decompress(RULES.read_bytes()))
        env={**os.environ,'TEMP':str(tmp),'TMP':str(tmp),'B21_SITE_FILTER':str(data),'B21_POLY_ONLY':'0','B21_ROOT_ONLY':'0'}
        for run in range(3):
            f=AW/'A0022Flow.cs';files=[f]
            if run==2:
                f=tmp/'Flow.cs';f.write_text(source(),encoding='utf8');files=[f,WORK/'B21SiteRules.cs']
            exe=tmp/('Inv%d.exe'%run);p=tmp/('data%d.txt'%run)
            subprocess.run([CSC,'/nologo','/optimize+','/platform:x64','/main:B21FreeSpectrum','/out:'+str(exe),e,*files],cwd=TRACK,env=env,check=True)
            subprocess.run([exe,p,'1' if run==0 else '2'],cwd=TRACK,env=env,check=True);out.append(sorted(map(int,p.read_bytes().splitlines())))
    assert set(out[2])<=set(out[1])<=set(out[0]) and set(out[0])=={m for m in range(128) if bool(m&32)==bool(m&64)}
    return out

def geom():
    bg=base();h={};rr=read_chosen(PAIR,[1]*256,{2*m for m in range(128)})
    for m in range(128):
        den,r=rr[2*m];a=Z+Z
        for i,(j,k) in enumerate(HS):a[j,k]=a[k,j]=fmpq(r[0].get(i,0),den)
        h[m]=a
    left=dualform({f:fmpq((i*17+3)%11-5) for i,f in enumerate(M4)})
    right=dualform({f:fmpq((i*13+5)%17-8) for i,f in enumerate(M4)})
    return bg,h,left,right

def independent(data,m,paired,direction):
    bg,h,L,R=data;ids=[i for i in range(7) if m>>i&1];b=1<<len(ids);pb=b if paired else 0;tb=(2 if paired else 1)*b if direction is not None else 0
    layers=b*(2 if paired else 1)*(2 if direction is not None else 1)
    orig={s:sum(1<<j for i,j in enumerate(ids) if s>>i&1) for s in range(b)}
    x=fork(bg);x.P=[(0,)*11]*layers;x.n=(layers-1).bit_count()
    for k in range(1,layers):
        controls();s=orig[k%(b)];a=Z
        if tb and k&tb:a=(ETA if direction==66 else metric_column(direction)) if k==tb else Z
        elif pb and k&pb:a=h[s]
        elif s:a=bg.h[s]
        x.h[k]=a;x.c[k]={};x.refresh(k)
    D=all_sources(x,R,layers-1)[layers-1];return sum((a*D.get(i,0) for i,a in L.items()),fmpq(0))

def probe_open(chosen,raw):
    d,rows=chosen
    return (sum((fmpq((i*17+3)%11-5)*v*((j*13+5)%17-8) for i,row in enumerate(rows) for j,v in row.items()),fmpq(0))/d)==raw

def dense_trace(left,right,i,j):
    def mat(z):
        d,rows=z;v=[0]*(330*330)
        for i,r in enumerate(rows):
            for j,n in r.items():v[330*i+j]=n
        return fmpz_mat(330,330,v),d
    @cache
    def K(k):
        a,b=HS[k];dw=[dC(EYE[z]) for z in (a,b)];z=dw[0]@free()[0]@dw[1].T
        if a!=b:z=z+z.T
        return fmpz_mat(z.toarray().tolist())
    a,da=mat(left);b,db=mat(right);v=K(i)*b*K(j)
    return fmpq(sum(x*y for x,y in zip(a.entries(),v.entries())),da*db)

def paired_probes():
    from struct import Struct
    from B21_pair_geometry import OUT
    data=memoryview(gzip.decompress(OUT.read_bytes()));at=0;i32=Struct('<i')
    def integer(keep):
        nonlocal at
        n=i32.unpack_from(data,at)[0];at+=4
        z=int.from_bytes(data[at:at+n],'little',signed=True) if keep else 0;at+=n;return z
    out=[]
    for m in range(128):
        val=0;den=1
        for tag,size in enumerate([330]+[165]*11+[66]):
            d=integer(tag==0)
            if tag==0:den=d
            for i in range(size):
                count=i32.unpack_from(data,at)[0];at+=4
                for k in range(count):
                    j=i32.unpack_from(data,at)[0];at+=4;v=integer(tag==0)
                    if tag==0:val+=((i*17+3)%11-5)*v*((j*13+5)%17-8)
        at+=44;out.append(fmpq(val,den))
    assert at==len(data);return out

def main(verify):
    tic=perf_counter();controls();inv=endpoints();core=read('physical-HCC-cubic-pair');assert set(core['active_paired_boson_masks'])<=set(inv[-1])
    data=geom();bg,H,L,R=data;P={};V={};direct=[];flat=[];idx=lambda h:HS.index(tuple(sorted(dual[i] for i in HS[h]))) if h<66 else 66
    for h in range(67):
        rr=gzip.decompress(path(h).read_bytes()).splitlines();hv=idx(h);sample={}
        if h in SAMPLES:sample=read_chosen(binary(h),[330]*(2*len(MS)),set(range(2*len(MS))))
        for row in rr:
            z=row.split()
            if z[0]==b'v':
                m,a,d,b,e=map(int,z[1:]);p=fmpq(a,d);v=fmpq(b,e);P[m,h]=p;V[127^m,hv]=v
                if h in SAMPLES and m in MS:
                    j=MS.index(m);assert probe_open(sample[2*j],p) and probe_open(sample[2*j+1],v)
                    for paired,k,di,want in [(True,m,h,p),(False,127^m,hv,v)]:
                        if k.bit_count()>2:continue
                        got=independent(data,k,paired,di);assert got==want,('arbitrary metric perturbiner',k,h,paired,got,want)
                        direct.append([h,k,paired,str(got)])
            elif z[0]==b't':
                m,i,j,num,den=map(int,z[1:]);v=dense_trace(sample[2*MS.index(m)],sample[2*MS.index(m)+1],i,j)
                assert v==fmpq(num,den) and v;flat.append([h,m,i,j,str(v)])
    # The coefficient of H=g differentiates the four-form density with homogeneity 11/2-4.
    pure=all_sources(bg,R,127);u={m:sum((a*d.get(i,0) for i,a in L.items()),fmpq(0)) for m,d in pure.items()}
    paired=paired_probes();weyl=[]
    for m in inv[0]:
        controls();left=fmpq(0);right=fmpq(0)
        for s in subsets(m):
            if bool(s&32)!=bool(s&64):continue
            g=ETA if s==0 else bg.h[s];a=H[s]
            for k,(i,j) in enumerate(HS):
                if g[i,j]:left+=g[i,j]*V[m^s,k];right+=g[i,j]*P[m^s,k]
                if a[i,j]:right+=a[i,j]*V[m^s,k]
        assert left==3*u[m]/2,('pure local Weyl',m,left,u[m])
        assert right==3*paired[m]/2,('paired Weyl on every admissible mask',m)
        if m.bit_count()<=3:
            want=independent(data,m,True,None);assert right==3*want/2,('paired local Weyl',m,right,want)
            weyl.append([m,str(left),str(right)])
    assert direct and any(F(a[-1]) for a in direct) and len(flat)>=4
    res=dict(original_two_axis_measured_HCC_masks=inv,dense_four_form_contractions=flat,independent_formal_metric_insertions=direct,
        pure_and_paired_Weyl_masks_each=len(inv[0]),additional_independent_paired_geometry=weyl,
        definition='Finite square-free variation of the full metric volume and raised four-form action at two dense test four-forms, with an independent constant metric probe and the solved paired graviton as another formal variable. Reconstruct both virtual form propagators directly from the Cartesian exterior derivative and the three-form inverse. All 64 pure and all 64 paired-background Weyl coefficients agree. Native A22 and B21 counting programs independently list every admissible end assignment in the three successive inventories.')
    print(record('HCC-Cartesian-check',res,verify),len(direct),len(flat),list(map(len,inv)),flush=True)
    timing('HCC-Cartesian-check',dict(wall_seconds=perf_counter()-tic),verify)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)
