"""Unraised marked terms of B7's raised-k1 3321 B0 read, fixed-order source calculation.
Use five full angular samples and replay both central columns independently at one root."""
from A0011_velocity_native import native,F,P,central,frame,install
from A0011_velocity_source import h01,rays
from A0011_velocity_poles import get
from A0010_verify_matrix import W,controls,read
from A0010_resume import robust
from A0010_rank_batch import DIRS
from replay_A0010 import digest
from fractions import Fraction as Q
from flint import nmod_mat
from contextlib import redirect_stdout
from io import StringIO
import numpy as np,json,sys
class Probe:
    h=staticmethod(F.h);const=staticmethod(F.const);solve3=staticmethod(F.solve3);dar=staticmethod(F.dar)
    @staticmethod
    def setring(shape):F.setring((0,))
    @staticmethod
    def var(n):return F.const(0)
def choices(j):
    install();valid=[]
    for t in (1,2,-1,-2,3,0,-3,4,5,6):
        for d in DIRS:
            try:
                for i in range(7):
                    if j==i:continue
                    with frame(Probe,j,i) as f:L,R,rf,p,s=f(j,i,4,t,central.XI,None,d)
                    hc=np.array([rf(k,int(k==2)) for k in range(3)],dtype=object)
                    assert len(F.reduce(hc,5)[1])==3
            except (ValueError,ZeroDivisionError,AssertionError,StopIteration):continue
            valid.append([t,d]);break
        if len(valid)==5:break
    assert len(valid)==5;return valid
def red(x):
    v=Q(str(x));return v.numerator*pow(v.denominator,-1,P)%P
def main(j):
    assert j in (4,5,6);controls();src=['A0011_higher_blocks.py','A0011_velocity_native.py','A0011_velocity_source.py',
        'A0011_velocity_poles.py','A0011_source_frame.py','A0010_Qinner.py','A0010_Qtoric.py']
    bb=W.parents[1]/'two-loop-B/work';files=[W/n for n in src]+[bb/n for n in
        ('B6-3321-coherent.json','B7-small-velocity.json','B7-hard-flags.json','B6_Q_orbit_project.py','B6_orbit_native.dll')]
    sig={p.name:digest(p) for p in files};path=W/f'A0011-higher-3321-k1-B0-mark{j}.json'
    p=read(path) if path.exists() else dict(inputs=sig,mark=j,field=P,hard_flag=rays(),values={})
    assert p['inputs']==sig
    def save():
        ft=path.with_suffix('.tmp');ft.write_text(json.dumps(p,separators=(',',':')));robust(ft,path)
    ts=choices(j);summary=[]
    for t,d in ts:
        value=[0]*10
        for i in range(7):
            if i==j:continue
            controls();k=f'{t}/{i}'
            if k not in p['values']:
                with redirect_stdout(StringIO()):v=native(j,i,t,d)
                pole=get(j,i,t,d);assert len(pole)==10
                if not p['values'] or (j==6 and i==3 and t==1):assert v[:2]==h01(j,i,t,d)[0]
                p['values'][k]=dict(contact=v,inner=list(map(str,pole)),angular_direction=d)
                save();print(j,k,flush=True)
            row=p['values'][k];v=row['contact']+[sum(map(red,row['inner']))%P]
            value=[(x+y)%P for x,y in zip(value,v)]
        summary.append(value)
    deg=4-(3 if j in (4,5) else 2)
    mat=nmod_mat([[t**h for h in range(4)] for t,d in ts[:4]],P);C=mat.inv()*nmod_mat(summary[:4],P)
    t=ts[-1][0];assert nmod_mat([[t**h for h in range(4)]],P)*C==nmod_mat([summary[-1]],P)
    coeff=[int(C[deg,k]) for k in range(10)]
    p['angular_harmonics']=[[int(x) for x in row] for row in C.tolist()]
    p['projected']=coeff;p['full_GX_marked_first']=(coeff[8]+coeff[9])%P;save()
if __name__=='__main__':main(int(sys.argv[1]))

