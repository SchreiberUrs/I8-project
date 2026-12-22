"""First-velocity contact and exchange integrands on the raised-k1 3321 B0 tester.
Only its unraised marked terms can use the old coherent screen projectors."""
from A0011_source_frame import data,read,W
from A0010_Q3210 import bw
from A0010_chart import install
import A0010_modcut as cut
import B6_central3321 as central
import B6_Q_one_contacts as one
import B6_Q_orbit_project as native
import B6_Q_project as project
from B6_simple_gauge import simple
from fractions import Fraction as Q
from contextlib import contextmanager,redirect_stdout
from io import StringIO
from pathlib import Path
from hashlib import sha256
import inspect,sys,json,numpy as np
K=(1,3,3,2)
# These two high spectators carry no longitudinal degree. Use generic
# representatives until polynomiality is checked on the summed read.
def rays():
    x=read(bw/'B7-hard-flags.json')['3321/1']['flags'][0]
    a,b=[(v,-u) for u,v in x]
    return (a,(2,3),(-1,2),b)
def make(func,changes,extra):
    s=inspect.getsource(func)
    for old,new in changes:
        assert s.count(old)==1,(func.__name__,old)
        s=s.replace(old,new)
    ns=dict(func.__globals__,**extra);exec(compile(s,func.__name__+'-velocity','exec'),ns)
    return ns[func.__name__]
@contextmanager
def frame(F,j,i,order=1,balanced=True,rs=None):
    assert j!=3 and 0<=order<=1
    orig=cut.frame;rs=rays() if rs is None else rs
    start=inspect.getsource(orig);beg=start.index('    F.setring(shape)');end=start.index('    v,w=',beg)
    init="""    F.setring(shape+(order,));sc={j:F.var(0),**{k:F.var(h) for h,k in enumerate(others,1)}};t=sc[j];s=sc[i] if soft else F.const(1)
    xi=[F.const(x) for x in xi];xi[0]+=F.var(4)
    if balanced:
        src,base=data(rs,xi,[sc[k] for k in range(3,7)],0,F.const(0),F)
    else:
        src=[four((x,1),r) for x,r in zip(xi,rs)]
        base=[four((1,0),r) for r in ((1,0),(0,1),(-1,-1))]+[a.copy() for a in src]
        for k,q in enumerate(src,3):
            for h in (0,1):base[h][:,0]-=q[:,0]*(sc[k]*rs[k-3][h])
            base[k][:,1]=q[:,1]*sc[k]
"""
    alpha={k:3-K[k-3]+int(order and k==3) for k in range(3,7)}
    fn=make(orig,[(start[beg:end],init),('if g);u[idx]', 'if F.h(g));u[idx]')],dict(alpha=alpha,F=F,order=order,balanced=balanced,data=data))
    def adapter(mark,em,spin,th,xi,ignored,d):
        assert (mark,em)==(j,i)
        return fn(j,i,spin,th,xi,rs,d)
    cut.frame=adapter
    try:yield adapter
    finally:cut.frame=orig
def projector():
    return make(native.project,[('repeat=4))[1:]','repeat=len(J.shape_)))[1:]'),('np.full(15,1000','np.full(len(dirs),1000'),('(len(pp),15)','(len(pp),len(dirs))')],{})
def contact(j,i,th,d,order=1,balanced=True,rs=None):
    old=project.project;project.project=projector()
    try:
        with frame(one.J,j,i,order,balanced,rs),simple():v=one.evaluate(j,i,th,0,d,row=0)[0]
    finally:project.project=old
    return [[str(x) for x in row] for row in v]
def h01(j,i,th,d,order=1,balanced=True,rs=None):
    install();F=central.F
    with frame(F,j,i,order,balanced,rs) as f:L,R,row,pre,s=f(j,i,4,th,central.XI,None,d)
    vals=[];H=None
    for sp,name in [(3,'psi'),(4,'grav')]:
        z=central.detector(0,name+str(j-3))
        if z is None:vals.append([0,0]);continue
        words,pp,A=z
        m=central.minors(j,i,row,s,words);v=central.pull(m,pp,A)
        if not np.any(v):vals.append([0,0]);continue
        if H is None:H=central.fast(central.covariants(L,R))
        a=F.mul(F.mul(H,v[:,None,:]).sum(axis=-1)%F.P,F.const(pre).v)
        vals.append(a[F.coords.index((sp-2,*F.shape_[1:]))].tolist())
    return vals
def check():
    src=read(bw/'B6-3321-rational-dual-0.json')
    for key in ['6/1/0','4/1/0','5/1/0','4/2/1']:
        if key not in src['values']:continue
        j,t,i=map(int,key.split('/'));v=src['values'][key];rs=tuple(map(tuple,central.FLAGS[0]))
        z=h01(j,i,t,v['dir'],0,False,rs)
        def red(x):
            x=Q(x);return x.numerator*pow(x.denominator,-1,65537)%65537
        assert z==[[red(q) for q in r[:2]] for r in v['v'][0]]
        return dict(archived_minimal_control=key,columns_h0_h1=z)
    raise ValueError('no control')
if __name__=='__main__':
    if len(sys.argv)==1:print(json.dumps(check()))
    else:
        method,j,i,th=sys.argv[1:5];d=tuple(map(int,sys.argv[5:]))
        with redirect_stdout(StringIO()):v=(contact if method=='Q' else h01)(int(j),int(i),int(th),d)
        print(json.dumps(v))

