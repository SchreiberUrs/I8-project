"""First-higher source contraction with modular frames, exact Bose-incidence and good denominators.
The exact integer contraction can be applied to arbitrary lifts of the input jets:
its coordinate polynomial reduces to the same value for every such lift."""
from A0011_velocity_source import frame,central,one,projector,install,rays,bw,read,W
import B6_extended as ext
from B6_Q_volumes import features
from flint import fmpq
from functools import cache
from contextlib import redirect_stdout
from io import StringIO
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import json,numpy as np,sys
F=central.F;J=one.J;P=65537
@cache
def setup():
    n=one.setup();assert n==9;one.S.features=features
    return projector()
def signed(z):return (int(z)+P//2)%P-P//2
def red(v):return (int(v.p)*pow(int(v.q),-1,P))%P
def native(j,i,theta,d,order=1,balanced=True,rs=None):
    install();contract=setup()
    with frame(F,j,i,order,balanced,rs) as f:L,R,row,pre,s=f(j,i,4,theta,central.XI,None,d)
    original=tuple(F.coords);lookup={k:i for i,k in enumerate(original)}
    k=(1,*F.shape_[1:])  # B0 has only the spin-3/2 piece for every unraised mark.
    test=ext.ap.pull_sectors('0psi'+str(j-3),j,i,row,s)
    ws=[F.mul(w,F.const(pre).v[:,None]) for w in test]
    supp=[a for q,a in enumerate(original) if all(u<=v for u,v in zip(a,k)) and any(np.any(w[q]) for w in ws)]
    if not supp:return [0]*9
    lo=tuple(map(min,zip(*supp)));cap=tuple(v-u for u,v in zip(lo,k));J.setring(cap)
    gi=[lookup[q] for q in J.coords]
    def convert(A):
        out=np.empty(A.shape,dtype=object)
        for ix in np.ndindex(A.shape):
            x=F.const(A[ix]).v;out[ix]=J.Q(tuple(fmpq(signed(x[q])) for q in gi))
        return out
    wi=[lookup[tuple(a+b for a,b in zip(q,lo))] for q in J.coords]
    vals=[((w[wi]+P//2)%P-P//2).astype(object) if np.any(w[wi]) else None for w in ws]
    ret=contract(convert(L),convert(R),[(cap,vals,[1]*3)])[0]
    return [red(v) for v in ret]
def check():
    src=read(bw/'B6-3321-rational-dual-0.json')
    checks=[]
    for key in ('6/1/0','4/1/0'):
        j,t,i=map(int,key.split('/'));z=src['values'][key]
        v=native(j,i,t,z['dir'],0,False,central.FLAGS[0]);r=[Q(a) for a in z['v'][0][0]]
        assert v==[a.numerator*pow(a.denominator,-1,P)%P for a in r],(key,v,r)
        checks.append([key,v])
    return dict(matched_ordinary_contacts=checks,prime=P)
if __name__=='__main__':
    with redirect_stdout(StringIO()):
        ans=check() if len(sys.argv)==1 else native(int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),list(map(int,sys.argv[4:])))
    print(json.dumps(ans))

