"""The full longitudinal RS transfer equals the spinor FP transfer on a flux cut."""
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import central_torsion as ct
import rotated_physical_cut as rot
r,s,B=ct.r,ct.s,ct.b
HERE=Path(__file__).resolve().parent
PINS={"central_torsion.py":"51d7f7c79cb1edaa13198c4372910cd55913d45d4904333a50bd83431419ad71",
      "rotated_physical_cut.py":"43814d47033f6722c56b57d0234ad85cda19aeb9413d15ca320b752c0d3e0957"}
order=tuple(range(5)); point=(1,2,3,4,5,6)
triples=((7,6,8),(9,7,5),(6,9,0),(5,7,6),(7,0,1))


def column(p): return {1<<i:a for i,a in enumerate(p) if a}
def gauge(p,z): return {32*i+k:a*c for i,a in enumerate(p) if a for k,c in z.items()}


def waves(t):
    ps,_=s.waves(order,point,Q(t))
    fs=[]
    for j,T in enumerate(triples):
        k,sg=B.wedge(T)
        h=tuple(y-x for x,y in zip(ps[j],ps[j+1]))
        C=rot.transport({k:sg},j,h)
        fs.append(s.derivative(h,C,1))
    return ps,fs


def direct_jet():
    ns=[tuple(Q(x,sum(point)) for x in a)+(Q(0),)*6 for a in r.cut.routed(order,point)]
    N=(Q(0),)*10+(Q(1),)
    base=gauge(ns[5],{4:1}); slope=gauge(N,{4:1})
    def prop(p,z): return s.add(*((a/81,r.operate(z,lambda j:r.prop(i,j))) for i,a in enumerate(p) if a))
    slope=s.add((1,prop(ns[5],slope)),(1,prop(N,base)))
    base=prop(ns[5],base)
    for j in range(4,-1,-1):
        k,sg=B.wedge((j,)+triples[j]); F={k:Q(sg)}
        slope=s.add((1,s.spin(slope,F,ns[j])),(1,s.spin(base,F,N)))
        base=s.spin(base,F,ns[j])
    return slope.get(3,0)


if __name__=="__main__":
    for n,h in PINS.items(): assert sha256((HERE/n).read_bytes()).hexdigest()==h
    n=0
    for t in (1,-1):
        ps,fs=waves(t)
        for j,F in enumerate(fs):
            L,R=ps[j:j+2]
            for m in range(32):
                eta=ct.gamma(column(R),{m:1})
                rhs=ct.gamma(column(L),ct.gamma(F,eta))
                lhs=s.spin(gauge(R,eta),F,L)
                assert lhs=={i:c/12 for i,c in gauge(L,rhs).items()}
                n+=1
    x=Q(-20,21)*Q(7,9)*Q(-491520,16807)/12**5
    assert direct_jet()==x
    print("full one-step gauge identities",n,"five-step unprojected longitudinal normal",x)
