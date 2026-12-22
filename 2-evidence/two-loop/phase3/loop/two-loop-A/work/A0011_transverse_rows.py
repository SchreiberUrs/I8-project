"""Transpose the B7 raised k1 B1 velocity current on every unraised mark.
The floor on the transverse channel is zero instead of two, at equal order.
Include the signed raw coefficients and compare the combined channels with literal Ward variation."""
from A0011_velocity_source import W,bw,read,make
from A0010_verify_matrix import controls
from replay_A0010 import digest
import B6_ordinary_3321 as ordinary
from B6_ordinary_check import literal
from B6_normal import do
from random import Random
from hashlib import sha256
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json
def raw(seed,f):
    row=make(ordinary.row,[('def row(z):','def row(z,f):'),('record(0,(h==1)&allok,(8-h)*W[2])',
    'if f:record(0,(h==f-1)&allok,(8-h)*W[f])'),('if n==2:record(1,(h==2)&allok,SCALE)',
    'if n==f:record(1,(h==f)&allok,SCALE)'),('(h>=2)','(h>=f)')],{})
    return row(seed,f)
def rr():return read(bw/'B7-small-velocity.json')['groups']['3321'][1]
def inputs(ch):
    if ch=='y':return dict((k,int(v)) for k,v in rr()['y']),2
    return {k:int(Q(v)) for i,k,v in rr()['z'] if i==ch},0
def stats(r):
    a=np.array(sorted(r.items()),dtype='<i8').reshape(-1,2)
    return dict(terms=len(r),l2=sum(v*v for v in r.values()),sha256=sha256(a.tobytes()).hexdigest())
def frame(ch):
    s,f=inputs(ch);return raw(s,f)
def main():
    controls();out=[];rng=Random(11073321)
    for ch in ['y',*range(7)]:
        controls();seed,f=inputs(ch);r=raw(seed,f);co={}
        for d in r:
            for k,v in d.items():co[k]=co.get(k,0)+v
        if ch=='y':
            for c,d in enumerate(r):
                assert d==dict((int(k),int(v)) for k,v in np.load(bw/f'B6-3321-r1-c{c}.npy'))
        else:assert not r[0]
        checks=[]
        for c,d in enumerate(r):
            for k in rng.sample(sorted(d),min(2,len(d))):
                a=literal(k,seed,caps=(f,6,6,4));assert a==co[k],(ch,c,k,a,co[k])
                checks.append([c,k,int(a)])
        marks=[]
        for c,(j,n) in enumerate(((1,5),(2,5),(3,3)),2):
            dn,d=do(r[c],j,n,'raise');marks.append(dict(mark=j,divisor=840*dn,**stats(d)))
        out.append(dict(velocity=ch,seed_floor=f,raw=[stats(d) for d in r],literal=checks,unraised_gravitino=marks))
    return dict(rows=out,inputs={p.name:digest(p) for p in (Path(__file__),bw/'B6_ordinary_3321.py',bw/'B6_ordinary_check.py',
      bw/'B6_normal.py',bw/'B7-small-velocity.json',bw/'B6_homotopy.py')})
if __name__=='__main__':print(json.dumps(main(),indent=1))
