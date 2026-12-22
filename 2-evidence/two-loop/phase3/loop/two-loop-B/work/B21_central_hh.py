"""Integrate the last three-even-mark family, with two free intermediate gravitons and the paired HH Hessian."""
import argparse
from fractions import Fraction as F
from functools import cache
import os,subprocess
from B21_common import WORK,controls,record,timing,perf_counter,sha256,json
from B21_mixed import CSC,IN
from B21_form import OPEN as PURE
from B21_pair_hh_einstein import OUT as HH
from B21_hessian import HS,dual
from B21_cartesian_check import read_chosen
from B21_kernels import save
from B19_scratch import scratch
from A0012_physical_kernels import free
from flint import fmpz_mat,fmpq

def dense(cases):
    ids=set();ih=set();dec=[]
    for m,u,key,x,d in cases:
        a,re=divmod(key,78**2);b,c=divmod(re,78);v=127^m^u;assert a<11 and c<11
        ai=89*u+1+a;ci=89*v+1+c;bi=78*m+(0 if b==77 else b+1)
        ids.update((ai,ci));ih.add(bi);dec.append((m,u,a,b,c,ai,bi,ci,fmpq(x,d)))
    pure=read_chosen(PURE,[165]*(128*89),ids);paired=read_chosen(HH,[66]*(32*78),ih)
    @cache
    def matrix(which,j):
        d,r=(pure if which==0 else paired)[j];nr=165 if which==0 else 66;z=[0]*(nr*66)
        for i,row in enumerate(r):
            for c,v in row.items():z[66*i+c]=v
        a=fmpz_mat(nr,66,z);return (-a.transpose() if which==0 else a),d
    gc=fmpz_mat(free()[0].toarray().tolist());gh=fmpz_mat(66,66)
    for i,(a,b) in enumerate(HS):
        j=HS.index(tuple(sorted((dual[a],dual[b]))));gh[i,j]=9*(1+(a==b))
        if dual[a]==b:
            for j,(r,s) in enumerate(HS):
                if dual[r]==s:gh[i,j]-=2
    out=[]
    for m,u,a,b,c,ai,bi,ci,ref in dec:
        A,da=matrix(0,ai);B,db=matrix(1,bi);C,dc=matrix(0,ci)
        q=gh*B*gh*A*gc;val=-fmpq(sum(x*y for x,y in zip(q.entries(),C.entries())),81*da*db*dc)
        assert val==ref and val,(m,u,a,b,c,val,ref);out.append([m,u,a,b,c,str(val)])
    assert out;return out

def main(verify):
    controls();tic=perf_counter();site=json.loads((WORK/'B21-site.json').read_bytes())
    inv=json.loads((WORK/'B21-coupled-mark-inventory.json').read_bytes())
    allow={(m,u) for m,u,r,f,g in inv['two_even_flips'] if r==1 and f==g==0}
    assert len(allow)==243
    with scratch('check-native-') as tmp:
        env={**os.environ,'TEMP':str(tmp),'TMP':str(tmp)};exe=tmp/'CentralHH.exe';pts=tmp/'mom.txt';out=tmp/'out.txt'
        p=site['momenta'];x=[[sum(p[j][i] for j in range(7) if m>>j&1) for i in range(11)] for m in range(128)]
        pts.write_text('\n'.join(' '.join(map(str,r)) for r in x)+'\n',encoding='ascii')
        fs=['B21Mixed.cs','B21Sew.cs','B21Moment.cs','B21ThreeForm.cs','B21Coupled.cs','B21CentralHH.cs']
        subprocess.run([CSC,'/nologo','/optimize+','/platform:x64','/r:System.Numerics.dll','/main:B21CentralHH','/out:'+str(exe),
                        *(WORK/f for f in fs)],env=env,cwd=WORK,check=True)
        subprocess.run([exe,IN,PURE,HH,WORK/'B21-extra-even-moments.bin.gz',pts,out],env=env,cwd=WORK,check=True)
        raw=out.read_bytes().replace(b'\r\n',b'\n')
    t0=perf_counter();seen=set();n=0;cycles=0;val=F();hold=[];rows=[]
    for line in raw.splitlines():
        a=line.split();z=list(map(int,a[1:]))
        if a[0]==b'q':hold.append(z);continue
        m,u,nz,c,w,d=z;assert (m,u) not in seen;seen.add((m,u));x=-F(640*w,3*d);n+=bool(x);cycles+=c;val+=x
        rows.append([m,u,nz,c,str(x)])
    assert seen==allow and n and val;checks=dense(hold);save(WORK/'B21-central-HH-sews.txt.gz',raw,verify)
    res=dict(A22_grouped_orbits=len(seen),nonzero_integrals=n,integrated_routing_reversals=len(seen),nonempty_Cartesian_component_cycles=cycles,
        full_action_and_theta_over_pi=str(val),all_orbits=rows,independent_dense_integer_contractions=checks,payload_sha256=sha256(raw).hexdigest(),
        definition='Both outer marks are mixed vertices carrying one of the two external forms. The central full metric Hessian carries the paired external gravitini and any subset of the five external metric waves. Every weighting and both de Donder trace subtractions are included. All 3^5 words were independently integrated with their two exterior roles interchanged.')
    print(record('all-central-HH',res,verify),len(seen),n,flush=True)
    timing('all-central-HH',dict(native_and_io_seconds=t0-tic,wall_seconds=perf_counter()-tic),verify)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)

