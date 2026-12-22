"""Lorentz exchange of the two charged slots on the released A12 hard centre."""
from fractions import Fraction as Q
from hashlib import sha256
import raw_neutral_chart as rc
pf,hc,ct,s,B=rc.pf,rc.hc,rc.pf.ct,rc.s,rc.B


def exchange(z,odd):
    return rc.frame(z,tuple(map(Q,hc.geom()[9]+(0,)*6)),odd)


if __name__=="__main__":
    assert sha256((pf.HERE/"raw_neutral_chart.py").read_bytes()).hexdigest()=="d8f795d5a7aa45c4d7b0fb13d2c1e17409ed8a533686f5a30b32707244b10d16"
    h=hc.geom()
    for a in range(4):
        Z=hc.exceptional(0,a); W=hc.exceptional(1,a)
        C=Z[8][1]; psi=Z[9][1]
        delta=s.add((1,W[9][1]),(256,exchange(C,False)))
        assert not s.derivative(h[9]+(0,)*6,delta,1)
        assert W[8][1]==s.add((-1,exchange(psi,True)))
        assert exchange(exchange(psi,True),True)==psi
        print("axis",a,"upper potential gauge difference components",len(delta),"spin exact",flush=True)
    _,states,_=hc.row(0,0,0)
    for _,z in states[:8]: assert exchange(z,False)==s.add((-1,z))
    # The rational spin lift on a top-spinor source, using the invariant unit normal vector as spectator.
    assert exchange({32*10+31:Q(1)},True)=={32*10+31:-1}
    for m in range(32):
        def gspin(j): return {a%32:c for a,c in exchange({32*10+j:Q(1)},True).items()}
        assert ct.beta(gspin(m),gspin(31^m))==-ct.beta({m:1},{31^m:1})
