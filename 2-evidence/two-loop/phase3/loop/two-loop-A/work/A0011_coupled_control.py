"""Independent calibration against the complete characteristic-zero minimal
missing-graviton contours. Use the ordinary kernel, one lower marked power
and the archived asymmetric recoil. No first-velocity data enter the target."""
import A0011_coupled_low as c
from A0011_velocity_source import make
from A0011_low_mhv import central
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json
def asym(ss,rs,xi,z,beta):
    F=c.low.J
    ls=[np.array([F.const(1),F.const(0)],object) for _ in range(3)]+[np.array(q,object) for q in [(xi[0]+z,1+z*beta),*[(y,1) for y in xi[1:]]]]
    for a in (0,1):
        for p,q,s in zip(ls[3:],rs,ss):ls[a]=ls[a]-p*(q[a]*s)
    return ls,[(1,0),(0,1),(-1,-1),*rs]
def main(group):
    c.controls();J=c.low.J;rs=central.FLAGS[0]
    geo=make(c.geom,[('fr=FunctionType(frames.__code__,dict(frames.__globals__,F=F))','fr=asym')],dict(asym=asym))
    totals=np.zeros((2,9),object)
    for i in (0,1,2,4,5,6):
        c.controls()
        def geom(i,beta,rs,balanced):return geo(i,beta,rs,J,[J.var(k) for k in range(4)],J.var(4))
        tar=(2,*c.target(group,i)[1:])
        fn=make(c.low.exact,[('target=(2 if higher else 1,2,2)','target=tar'),('4*840*dp','4*dp')],dict(tar=tar,geometry=geom,rows=lambda r,b:c.probes(group,r,b)))
        totals+=np.array([[Q(x) for x in v] for v in fn(i,1,rs,False,False)],object)
    ar=c.read(c.bw/f'B6-{group}-rational-dual-0.json')['summary']['3']
    vals=[[Q(x) for x in r[1]] for r in ar];assert totals.tolist()==vals,(totals,vals)
    return [[str(x) for x in r] for r in totals]
if __name__=='__main__':print(json.dumps(dict(minimal_controls={g:main(g) for g in ('3321','3111')},
    inputs={p.name:c.digest(p) for p in (Path(__file__),c.W/'A0011_coupled_low.py',c.bw/'B6-3111-rational-dual-0.json',
    c.bw/'B6-3321-rational-dual-0.json')}),indent=1))
