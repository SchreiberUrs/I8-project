"""Entire bare C short bubble on a generic lower common-C routing.
Compare the full direct projected normal integral with an independent strict
pinch identity after summing all virtual species.
"""
from A0012_multiray_cs import longtrace
from A0012_multiray_period import *
from pathlib import Path
import json,sys
def main(n):
    t=perf_counter();r=Path(__file__).parent
    if n==10:k=6;p=inputs(k)
    else:
        a=json.loads((r/f'A0012-lower-periods-{n}.json').read_bytes())
        k=a['rank'];p=a['families']['physical']['period']['momenta']
    s=shifts(p);R,x,B,O=algebra(k);T,_=longtrace(k,p,s);q2=sum((z*z*w for z,w in zip(x,dtype(k))),B+O)
    high=exp_poly(q2*q2*T,k);low=exp_poly(q2*T,k)
    # k=tq+z, l=(1-t)q-z with covariance K_s of z.
    # Full reduced short operator is -26(k²+l²) - 64(k.l)/3.
    a,u=project(s,[(0,0,high,-26,0),(0,1,high,Q(92,3),0),(0,2,high,Q(-92,3),0),
        (1,0,low,Q(-1012,3),Q(-184,3))])
    b,_=project(s,[(0,0,high,Q(-32,3),0)])
    assert a[0]==b[0] and a[1]
    print(json.dumps(dict(n=n,rank=k,strict=str(a[0]),normal=str(a[1]),counts=u,seconds=perf_counter()-t,
       scope='complete bare short bubble, oriented physical long C with n CS background insertions; all four virtual channels and their relative action/statistics weights included, common long factors stripped. Strict kinetic pinches are checked separately and are not applied to the normal derivative.'),indent=2))
if __name__=='__main__':main(int(sys.argv[1]))
