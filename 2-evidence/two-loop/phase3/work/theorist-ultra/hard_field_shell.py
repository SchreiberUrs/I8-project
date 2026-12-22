"""On both jets, the actual separated hard lines end in free gauge-fixed CJS fields."""
from fractions import Fraction as Q
from collections import Counter
from hashlib import sha256
import hard_raw_line as raw
pf,s,r,B=raw.pf,raw.s,raw.r,raw.B
bp=pf.bp
point=(1,2,3,4,5,6)


def field_defects(z0,z1,odd,p,d):
    A=tuple(dict(p).get(i,0) for i in range(11))
    n=(0,)*10+(1,)
    if odd:
        # z,deriv are coefficient vectors at integer nodes A+u n.
        tr=bp.filt.trace
        def divergence(Z,p):
            return s.add(*((c*p[r.dual(j//32)],{j%32:1}) for j,c in Z.items()))
        def sl(Z,p):
            return s.add(*((a,r.operate(Z,lambda j:r.lift_gamma(i,j))) for i,a in enumerate(p) if a))
        return (tr(z0),tr(z1),divergence(z0,A),s.add((1,divergence(z1,A)),(1,divergence(z0,n))),
                sl(z0,A),s.add((1,sl(z1,A)),(1,sl(z0,n))))
    H,C=bp.gauge_defects(z0,A)
    t,w=bp.gauge_defects(z1,A); tn,wn=bp.gauge_defects(z0,n)
    return H,C,s.add((1,t),(1,tn)),s.add((1,w),(1,wn))


def check(h,fs,o,src_odd):
    mixed=any(fs[i][0] for i in o)
    assert not (mixed and src_odd)
    count=Counter()
    sources=range(352) if src_odd else bp.allC+bp.allH
    for j in sources:
        z0,z1,d,degree=raw.integer_calculate(h,fs,o,point,j,src_odd)
        p=raw.route(h,o,point)[0]
        assert not any(field_defects(z0,z1,src_odd or mixed,p,sum(point))),(o,src_odd,j)
        count[(bool(z0),bool(z1))]+=1
    return dict(count)


if __name__=="__main__":
    assert sha256((pf.HERE/"hard_raw_line.py").read_bytes()).hexdigest()=="bc0e8309d7a3fca6c4d2c98c32051ae5de053f49ceb876080060fc5bade4d320"
    h,fs=raw.prepare(0,0,0)
    for pos in range(5):
        a=list((0,2,4,5)); a.insert(pos,8)
        b=list((1,6,3,7)); b.insert(pos,9)
        print(pos,"even, Rarita, mixed",check(h,fs,tuple(a),False),check(h,fs,tuple(a),True),check(h,fs,tuple(b),False),flush=True)

