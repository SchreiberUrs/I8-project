"""Longitudinal part of unraised B1 marked returns on the raised-k1 flag."""
from A0011_velocity_source import make,central,bw,W,read
from A0011_velocity_native import native,P
from A0011_higher_blocks import choices,red
from A0011_velocity_poles import get,inner,unpack
from A0010_verify_matrix import controls
from replay_A0010 import digest
from A0010_resume import robust
from fractions import Fraction as Q
from collections import defaultdict
from contextlib import redirect_stdout
from io import StringIO
from flint import nmod_mat
from functools import cache
from pathlib import Path
import sys,json
six_angles=make(choices,[('if len(valid)==5:break','if len(valid)==6:break'),('assert len(valid)==5','assert len(valid)==6')],{})
@cache
def contact(sp):
    name='psi' if sp==3 else 'grav'
    return make(native,[('k=(1,*F.shape_[1:])','k=(sp-2,*F.shape_[1:])'),("'0psi'+str(j-3)","'1'+name+str(j-3)")],dict(name=name,sp=sp))
@cache
def group(name,b,j):
    d=read(bw/'B6-3321-coherent.json')[1];g=defaultdict(list)
    for k,v in d['channels'][name][b].items():
        ws=sorted(unpack(int(k)),key=lambda x:((x>>(2*(j-3)))&3)!=2)
        g[tuple(ws[:2])].append((tuple(ws[2:]),v))
    return g
@cache
def den():return {k:dict(denominator=v) for k,v in read(bw/'B6-3321-coherent.json')[1]['denominators'].items()}
@cache
def pole(sp):
    name='psi' if sp==3 else 'grav'
    prep=make(inner.prepared,[("names=['low'] if j==3 else ['psi'+str(j-3),'grav'+str(j-3)]","names=[name0+str(j-3)]")],dict(groups=group,data=den,name0=name))
    return make(get,[("if not groups('psi'+str(j-3),2,j)","if not groups(name+str(j-3),2,j)")],dict(name=name,groups=group,prepared=prep))
def main(j):
    controls();fp=W/f'A0011-higher-3321-k1-B1-y-mark{j}.json'
    src=[Path(__file__),W/'A0011_higher_blocks.py',W/'A0011_velocity_native.py',W/'A0011_velocity_poles.py',W/'A0011_velocity_source.py',W/'A0011-transverse-rows.json',bw/'B6-3321-coherent.json',W/'A0011_source_frame.py']
    sig={f.name:digest(f) for f in src};z=read(fp) if fp.exists() else dict(prime=P,inputs=sig,values={})
    assert sig==z['inputs']
    def save():
        f=fp.with_suffix('.working');f.write_text(json.dumps(z,separators=(',',':')));robust(f,fp)
    a=read(bw/'B6-3321-rational-dual-0.json')['values'];b=read(bw/'B6-3321-Q-poles-0.json')['values']
    if 'control' not in z:
        t,i=1,0;key=f'{j}/{t}/{i}';c=a[key];d=c['dir'];checks=[]
        for sp in (3,4):
            with redirect_stdout(StringIO()):cs=contact(sp)(j,i,t,d,0,False,central.FLAGS[0])
            assert cs==list(map(red,c['v'][1][sp-3])),(key,sp,cs,c)
            v=pole(sp)(j,i,t,d,0,False,central.FLAGS[0]);q=sum(map(lambda x:Q(str(x)),v))
            assert q==Q(b[key]['values'][1][sp-3]),(key,sp,q,b[key])
            checks.append([cs,str(q)])
        z['control']=dict(minimal=key,checked=checks);save()
    ts=six_angles(j);summary=[[],[]]
    for t,d in ts:
        ss=[[0]*10 for _ in (3,4)]
        for i in range(7):
            if i==j:continue
            controls();k=f'{t}/{i}'
            if k not in z['values']:
                vals=[]
                for sp in (3,4):
                    with redirect_stdout(StringIO()):cs=contact(sp)(j,i,t,d)
                    v=pole(sp)(j,i,t,d);vals.append(dict(contact=cs,inner=list(map(str,v))))
                z['values'][k]=dict(spins=vals,angular_direction=d);save();print(j,k,flush=True)
            for s,v in enumerate(z['values'][k]['spins']):
                ss[s]=[(a+b)%P for a,b in zip(ss[s],v['contact']+[sum(map(red,v['inner']))])]
        for s,v in enumerate(ss):summary[s].append(v)
    out=[]
    for s,samples in zip((3,4),summary):
        mat=nmod_mat([[t**k for k in range(s+1)] for t,d in ts[:s+1]],P)
        A=mat.inv()*nmod_mat(samples[:s+1],P)
        for (t,d),row in zip(ts[s+1:],samples[s+1:]):assert nmod_mat([[t**k for k in range(s+1)]],P)*A==nmod_mat([row],P)
        out.append([int(a) for a in A.tolist()[4-(2 if j==6 else 3)]])
    z['projected_by_spin']=out;z['projected']=[(a+b)%P for a,b in zip(*out)];save()
if __name__=='__main__':main(int(sys.argv[1]))
