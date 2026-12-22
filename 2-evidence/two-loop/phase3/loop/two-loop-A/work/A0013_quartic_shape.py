"""Recover the full four-particle Mandelstam polynomial of the named
short-bubble family on the common transverse C tester, and verify off fit.
"""
from fractions import Fraction as Q
from itertools import permutations,combinations
from math import prod,gcd,lcm
from pathlib import Path
from time import perf_counter
import json
from A0013_null_family import massless,summed,transfer,independent,controls
ROOT=Path(__file__).resolve().parent
def chart(ts):
    qs=[Q(1,prod(t-u for u in ts if t!=u)) for t in ts];d=lcm(*(q.denominator for q in qs))
    w=[int(q*d) for q in qs];g=gcd(*w)
    return [(z//g*(1-t*t),z//g*2*t,z//g*(1+t*t)) for t,z in zip(ts,w)]
def dot(x,y):return x[0]*y[0]+x[1]*y[1]-x[2]*y[2]
def measure(ps,replay):
    controls();assert all(dot(p,p)==0 for p in ps) and not any(map(sum,zip(*ps)))
    a=[2*dot(ps[0],p) for p in ps[1:]];assert all(a) and sum(a)==0
    b=sum(s*s for s in a);c=prod(a);x,y=b**5,b**2*c**2
    z=transfer(summed(ps)[0])
    if replay:
        other=sum((independent([ps[i] for i in ix]) for ix in permutations(range(4))),Q())
        assert other==z
    return dict(momenta=ps,s_t_u=a,basis=[x,y],value=str(z),independent_two_loop_words=24 if replay else 0)
def main():
    t=perf_counter();checks=[measure(massless(4)[0],False),measure([(1,0,1),(-1,0,1),(0,1,-1),(0,-1,-1)],True),
        measure(chart((0,1,-1,3)),False),measure(chart((-2,0,1,4)),False),measure(chart((-2,0,1,5)),False)]
    ((a,b),(c,d))=[r['basis'] for r in checks[:2]];v,w=[Q(r['value']) for r in checks[:2]]
    det=a*d-b*c;assert det
    A=(v*d-b*w)/det;B=(a*w-v*c)/det
    assert all(x*A+y*B==Q(r['value']) for r in checks for x,y in [r['basis']])
    assert checks[0]['value']==json.loads((ROOT/'A0013-null-family_4-all.json').read_bytes())['period_minus_two']
    cost=json.loads((ROOT/'A0013-quartic-null-test.json').read_bytes())['worker_seconds']
    print(json.dumps(dict(coefficients_sigma2_5_and_sigma2_2_stu_2=[str(A),str(B)],
        first_two_rows_determinant=str(det),checks=checks,one_test_worker_seconds=cost,
        full_two_coefficient_test_forecast=2*cost,seconds=perf_counter()-t,
        meaning='The evaluated polynomial is the complete named C self-energy family. Its homogeneous Mandelstam basis applies to the whole common-form dressed necessary-zero tester, whose two full coefficients have not been evaluated.'),indent=2))
if __name__=='__main__':main()
