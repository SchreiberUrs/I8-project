"""Exact representative of the SL4 orbit classifying first-order neutral Killing seeds."""
from clebsch_killing_algebra import BAS,hc,ward_neutral,rmgrad,compress,kernels
from fractions import Fraction as Q
def run():
    h=tuple(map(Q,(1,0,0,0,0)));a=tuple(map(Q,(0,1,0,0,0)));C=tuple(sorted(hc.form(h,a).items()))
    F=[ward_neutral(h,C,m) for m in range(32)];T=[rmgrad(h,c)[0] for c in F]
    def ok(m,const):
        x=m&15
        if not m&16:return bool(x&1 or x&12!=12)
        return bool((x&1 or not x&12) and (not const or x&12!=12))
    for z,const in ((T,False),(F,True)):
        true=[m for m in range(32) if not z[m]];candidate=[m for m in range(32) if ok(m,const)]
        assert true==candidate,(true,candidate)
        K=kernels(compress(z,[]));assert K==[{m:Q(1)} for m in true],K
        print('constant' if const else 'gradient','canonical basis count',len(K),'forbidden masks',[m for m in range(32) if m not in true])
if __name__=='__main__':run()

