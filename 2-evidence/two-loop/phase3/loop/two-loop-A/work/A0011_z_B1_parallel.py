"""3321 raised k1 B1 parallel transverse part with fixed marked angular normal.
In this five-plane z6 = -tau; its ordinary transverse row has no graviton end term."""
from A0011_transverse_rows import frame as raw,do,bw,W,read,controls,digest
from A0011_velocity_source import frame,make,central
from A0011_velocity_native import native,ext
from A0011_higher_blocks import choices,red
from A0011_velocity_poles import get,inner,unpack
from A0010_resume import robust
from B6_normal import sortrows
from B6_extended import rows as old_rows
from fractions import Fraction as Q
from functools import cache
from collections import defaultdict
from flint import nmod_mat
from contextlib import redirect_stdout
from io import StringIO
from math import gcd
from pathlib import Path
import json,sys
@cache
def covectors():
    rr=raw(6);assert not rr[0] and not rr[5]
    cs={};ds={}
    for j,n in ((1,5),(2,5),(3,3)):
        dn,a=do(rr[j+1],j,n,'raise');ls=sortrows(a);den=840*dn
        for r in ls:
            for v in r.values():den=gcd(den,v)
        cs['psi'+str(j)]=[{str(k):v//den for k,v in d.items()} for d in ls];ds['psi'+str(j)]=dn*840//den
    return dict(denominators=ds,channels=cs)
# The raw chart uses the B7 annihilating graph convention on the single-leg Weyl word.
zframe=make(frame.__wrapped__,[('xi[0]+=F.var(4)','xi[0]+=F.const(0)'),('0,F.const(0),F)','0,-F.var(4),F)')],{})
@cache
def old_rows_with_doc():
    from types import FunctionType
    f=old_rows.__wrapped__;return FunctionType(f.__code__,dict(f.__globals__,DOC=[covectors()]))
@cache
def pullrows(name,b):
    return old_rows_with_doc()(name,b)
@cache
def group(name,b,j):
    g=defaultdict(list)
    for k,v in covectors()['channels'][name][b].items():
        ws=sorted(unpack(int(k)),key=lambda x:((x>>(2*(j-3)))&3)!=2)
        g[tuple(ws[:2])].append((tuple(ws[2:]),v))
    return g
def den():return {k:dict(denominator=v) for k,v in covectors()['denominators'].items()}
zprep=make(inner.prepared,[("names=['low'] if j==3 else ['psi'+str(j-3),'grav'+str(j-3)]","names=['psi'+str(j-3)]")],dict(groups=group,data=den))
getpol=make(get,[],dict(frame=zframe,groups=group,prepared=zprep))
native0=make(native,[],dict(frame=zframe))
def one(j,i,t,d):
    saved=ext.ap.rows;ext.ap.rows=pullrows
    try:
        with redirect_stdout(StringIO()):v=native0(j,i,t,d)
    finally:ext.ap.rows=saved
    return v,list(map(str,getpol(j,i,t,d)))
def main(j):
    controls();fp=W/f'A0011-higher-3321-k1-B1-z6-mark{j}.json';files=[Path(__file__),W/'A0011-normal-metric.json',
      W/'A0011-transverse-rows.json',W/'A0011_velocity_source.py',W/'A0011_source_frame.py',W/'A0011_velocity_native.py',W/'A0011_velocity_poles.py']
    sig={f.name:digest(f) for f in files};z=read(fp) if fp.exists() else dict(inputs=sig,values={})
    assert sig==z['inputs'];ts=choices(j);samples=[]
    def save():
        f=fp.with_suffix('.partial');f.write_text(json.dumps(z,separators=(',',':')));robust(f,fp)
    for t,d in ts:
        ss=[0]*10
        for i in range(7):
            if i==j:continue
            controls();key=f'{t}/{i}'
            if key not in z['values']:
                v,parts=one(j,i,t,d);z['values'][key]=dict(contact=v,inner=parts,angular_direction=d);save();print(j,key,flush=True)
            u=z['values'][key];ss=[(a+b)%65537 for a,b in zip(ss,u['contact']+[sum(map(red,u['inner']))])]
        samples.append(ss)
    mat=nmod_mat([[t**k for k in range(4)] for t,d in ts[:4]],65537);C=mat.inv()*nmod_mat(samples[:4],65537)
    assert nmod_mat([[ts[4][0]**k for k in range(4)]],65537)*C==nmod_mat([samples[4]],65537)
    z['projected']=[int(v) for v in C.tolist()[4-(2 if j==6 else 3)]];save()
if __name__=='__main__':main(int(sys.argv[1]))
