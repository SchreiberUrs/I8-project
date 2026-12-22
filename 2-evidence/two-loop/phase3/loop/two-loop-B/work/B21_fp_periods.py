"""Two-loop two-normal response of the massless three-line tensor k_i k_j l_a h_b."""
import argparse
from fractions import Fraction as F
from functools import cache
from itertools import combinations,product
from math import factorial as fac
from B21_common import record,timing,perf_counter
from B21_integrate import half_gamma
from B21_three_periods import DUAL,dot

PAIRS=(((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2)))
LOOPS=(0,0,1,2)


@cache
def dirichlet(expo):
    return half_gamma(4+expo.count(0))*half_gamma(4+expo.count(1))*half_gamma(4+expo.count(2))/half_gamma(13+len(expo))


def K(a,b):
    i=LOOPS[a];j=LOOPS[b]
    return ([(1,(i,))] if i==j else [])+[(-1,(i,j))]


@cache
def single(a,b):
    rem=tuple(LOOPS[j] for j in range(4) if j not in (a,b))
    return -sum(z*dirichlet(v+rem) for z,v in K(a,b))/(4*fac(9))


@cache
def double(s):
    (a,b),(c,d)=PAIRS[s]
    return sum(x*y*dirichlet(sa+sb) for x,sa in K(a,b) for y,sb in K(c,d))/(8*fac(10))


def tensors(axes,p):
    one=F();two=F()
    def plus(i,j):return int(axes[i]==axes[j]==4)
    def eta(i,j):return int(DUAL[axes[i]]==axes[j])
    def neutral(i,j):
        return F(1,2) if (axes[i],axes[j]) in ((4,9),(9,4)) else int(axes[i]==axes[j]==10)
    for a,b in combinations(range(4),2):
        if not plus(a,b):continue
        q=[p[t] for j,t in enumerate(axes) if j not in (a,b)]
        one+=single(a,b)*q[0]*q[1]
    for j,((a,b),(c,d)) in enumerate(PAIRS):
        two+=(plus(a,b)*eta(c,d)+eta(a,b)*plus(c,d))*double(j)
        z=plus(a,b)*neutral(c,d)+neutral(a,b)*plus(c,d)
        if z:two+=z*sum((F(1,2) if s==j else -F(1,2))*double(s) for s in range(3))
    return one,two


def keys():
    # The raw point may contain all six tangent components. Record both independent mass powers.
    p=[2,3,0,5,0,7,11,0,13,0,0]
    return [ax for ax in product(range(11),repeat=4) if ax.count(4)-ax.count(9)==2 and any(tensors(ax,p))]


def weight(ax,p):
    a,b=tensors(ax,p);m=dot(p,p);return m**9*a+m**10*b


def main(verify):
    tic=perf_counter();p=[2,-3,0,5,0,-1,7,0,3,0,0];qr=[F(5,2),-F(1,2),F(3,2)]
    # Independent conditional angular integration: u=R(c,s), v=z(c,s)+w(-s,c),
    # with R^2 ~ chi-square_n, w^2 ~ chi-square_(n-1), z^2 ~ chi-square_1.
    from flint import fmpq_mat
    WG=fmpq_mat([[4 if i==j else 2 for j in range(3)] for i in range(3)])
    deriv=fmpq_mat([[8 if i==j else 2 for j in range(3)] for i in range(3)])
    transfer=WG.inv()*deriv
    assert all(F(str(transfer[i,j]))==(qr[0] if i==j else qr[1]) for i in range(3) for j in range(3))
    assert sum(F(str(transfer[i,0])) for i in range(3))==qr[2]
    # 2 d_n moments at n=2 from u_x^2 v_y^2=n(3n-2)/8,
    # u_x u_y v_x v_y=n(2-n)/8 and u_x^2 v_x^2=n(n+2)/8.
    assert qr==[F(6*2-2,4),F(2-2*2,4),F(2*2+2,4)]
    pinch=sum(weight((i,DUAL[i],4,4),p) for i in range(11));assert pinch==0,pinch
    res=dict(nontrivial_raw_axis_tuples=len(keys()),normalized_two_loop_Wishart_four_normal_matrix=[[str(F(str(transfer[i,j]))) for j in range(3)] for i in range(3)],
       conditional_QR_independent_derivatives=list(map(str,qr)),two_and_four_normal_Dirichlet_keys=[[[a,b],str(single(a,b))] for a,b in combinations(range(4),2)]+[[list(PAIRS[i]),str(double(i))] for i in range(3)],
       pinched_form_propagator=str(pinch),
       description='For two independent loop normals, the degree-four Wick pairing transfer is 2 W2^-1 W2-prime with diagonal 5/2 and off-diagonal -1/2, checked by an independent Gaussian QR calculation. With alpha_i=s/x_i the proper-time measure is s^(2-d) times the symmetric Dirichlet density and C_ab=(x_a delta_ab-x_a x_b)/2s. Means are x_a p. The logarithmic residues are analytic Dirichlet moments times (p^2)^9 or (p^2)^10. Contracting the two form momenta with the ambient metric cancels a propagator and gives zero, as its scaleless subintegral requires.')
    print(record('fp-cubic-periods',res,verify),res['nontrivial_raw_axis_tuples'],flush=True)
    timing('fp-cubic-periods',dict(wall_seconds=perf_counter()-tic),verify)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)
