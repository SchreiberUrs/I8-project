"""Single k=1 connection, all three missing low levels; direct double shear check."""
from math import comb,factorial
from fractions import Fraction as F
from functools import cache
from A0010_3210_row import sgn
from A0010_trace import weight
from itertools import combinations
import json
@cache
def beta(h,n):
    assert n<h<=8
    return F(factorial(h-1-n)*factorial(8-h),factorial(8-n))
def subsets(m):
    y=m
    while True:
        yield y
        if y==0:break
        y=(y-1)&m
def direct(x,i,b):
    if not (x>>i&1) or b&~x or b>>i&1:return 0
    v=F(0);ib=1<<i
    for y in subsets(x):
        if not y&ib or b&~y:continue
        a=x^y;r=y^ib;t=r^b
        v+=F(sgn(y,a)*(-1)**a.bit_count()*sgn(ib,r)*sgn(b,t)*sgn(t,a),9-y.bit_count())
    return v
def run():
    cases=0
    for h in range(1,9):
        x=(1<<h)-1
        for i in range(h):
            for b in subsets(x^(1<<i)):
                n=b.bit_count()
                if n>2:continue
                ref=beta(h,n)*sgn(1<<i,x^(1<<i))*sgn(b,x^b^(1<<i))
                assert direct(x,i,b)==ref,(x,i,b)
                cases+=1
        assert beta(h,0)==weight(h)
    for n in range(3):
        for h in range(n+1,8):assert (8-h)*beta(h+1,n)==(h-n)*beta(h,n)
        assert (8-n)*beta(n+1,n)==(8-n)*beta(8,n)==1
    return dict(shear_cases=cases,levels={n:[str(beta(h,n)) for h in range(n+1,9)] for n in range(3)},endpoint_checks=True)
if __name__=='__main__':print(json.dumps(run(),indent=2))

