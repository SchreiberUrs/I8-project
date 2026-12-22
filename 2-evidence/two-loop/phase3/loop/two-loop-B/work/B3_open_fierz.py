"""Constant-ghost BV obstruction in the positive physical-volume sector.
The two auxiliary spin vectors are 1 and rho^u rho^v in the orthogonal
Clifford regular module. Extract t^2 to pair u and v exactly twice each.
"""
from B3_fierz import symmetric,eta,billabel
from collections import Counter
from fractions import Fraction as Q
X=(0,31)
Y=(1,14)
def bilinear(word,v):
    return sum(w*v.get(i,0)*v.get(j,0) for i,j,w in symmetric(word))

def pieces(a,flavours):
    def f(word):
        return sum(bilinear(word,v) for v in flavours)
    return [eta(a)*eta(b)*f((b,))*f((a,b)) for b in range(11)]

def main():
    x=Counter(X)
    y=Counter(Y)
    # B(x,y)=0 also kills every two-complement-index intermediate ghost:
    # its physical spinor operator commutes with all physical spin rotations.
    assert sum(x[31^j]*billabel(j)*v for j,v in y.items())==0
    for a in range(11):
        assert sum(pieces(a,[x]))==sum(pieces(a,[y]))==0
    samples={}
    for t in (-2,-1,0,1,2):
        ty=Counter({i:t for i in Y})
        together=dict(x)
        together.update(ty)
        for a in range(11):
            assert sum(pieces(a,[together]))==0
        samples[t]=sum(pieces(4,[x,ty]))
        assert samples[t]==8*t*t
    assert pieces(4,[x,y])==[0]*9+[4,4]
    # Polarization, with the two free complementary indices paired across the
    # two decorated spinor slots. Values at five t fix a quartic completely.
    distinct=8
    equal=0
    for N in range(1,7):
        trace=sum(equal if u==v else distinct for u in range(N) for v in range(N))
        assert trace==8*N*(N-1)
    # S_diff=-i c* V/8 and S_reducibility=+i b* c T/8 with b* leftmost.
    bracket=Q(1,64)
    return dict(open_Fierz_read=distinct,summed_polynomial="8*N*(N-1)",
                N_equals_2eps_linear_coefficient=-16,strict_A10_read=0,
                BV_open_read=str(bracket*distinct),BV_linear_epsilon=str(-16*bracket))
if __name__=="__main__":
    print(main())
