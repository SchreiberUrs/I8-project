"""Finite plane discrepancy of all two-Pauli-switch allocations in the complete signed short bubble."""
import argparse
from collections import defaultdict
from fractions import Fraction as F
from math import comb,factorial,prod
from B21_common import WORK,controls,record,timing,perf_counter,process_time,json
from B21_integrate import SHORT,half_gamma,dfact

DUAL=(5,6,7,8,9,0,1,2,3,4,10)
TRACES=WORK/'B21-two-switch-traces.txt'


def periods():
    def beta(a,h):return factorial(a-1)*half_gamma(h)/half_gamma(a+h)
    # t is the parameter of 1/(k+p)^2; the Gaussian mean equals -t p.
    # One normal covariance leaves Gamma(2-d), F=m t(1-t), in d=11-2 eps.
    const=SHORT/half_gamma(-4)*F((-1)**9,4*factorial(9))
    param=[const*beta(10,6),-const*beta(11,5)]
    def angular(degree):
        res=F()
        for j in range((16+degree)//2+1):
            a=16+degree-2*j
            factor=dfact(a-1) if degree==2 else a*dfact(a-2)
            angular_den=prod(11+2*t for t in range((degree+a)//2))
            res+=F((-1)**(a+j)*comb(a+j,j)*2**a*factor,angular_den)
        return SHORT*res/(2*half_gamma(5))
    rad=[angular(2)+angular(3),angular(3)]
    assert param==rad==[F(1,2700533976192000),-F(1,1485293686905600)]
    return param


def calculate(rows,doc):
    coeff=periods();blocks=defaultdict(dict);result=[]
    for m,mode,x,y,z,den in rows:blocks[m][mode]=[F(x,den),F(y,den),F(z,den)]
    ordered=F();active=0
    for m,by in sorted(blocks.items()):
        controls();p=[v+sum(doc['momenta'][j][i] for j in range(7) if m>>j&1) for i,v in enumerate(doc['momenta'][7])]
        mass=sum(p[i]*p[j] for i,j in enumerate(DUAL))
        assert (mass==0)==(m in (0,127))
        # n=e4+e9/2 and z=e10. Two equal 2n legs give an overall denominator of four.
        assert not any(by[1]);w=[a/4+b for a,b in zip(by[0],by[1])]
        if 2 in by:
            assert not any(by[3]) and by[2]==w
        unsigned=mass**9*(coeff[0]*w[0]+coeff[1]*(w[1]+w[2]))
        # -k on the form side of the outgoing Pauli switch; two inverse marks have positive product.
        one=F(1280,3*81)*unsigned
        # Reverse ordering reverses p and the numerator; exchanging the external odd labels also changes sign.
        ordered+=one;active+=one!=0
        result.append(dict(spinor7_boson_mask=m,spinor8_boson_mask=127^m,transfer_mass=mass,
                           normal_traces=list(map(str,w)),signed_one_orientation_over_pi=str(one)))
    total=6*ordered
    assert total and 1<=active<127
    return dict(allocations=128,nonresonant_allocations=126,nonzero_integrated_allocations=active,
                period_coefficients_by_simplex_and_independent_sphere=list(map(str,coeff)),
                individual_allocations=result,fixed_path_fixed_spin_order_over_pi=str(ordered),
                both_orientations_three_labelled_paths_over_pi=str(total),
                full_action_and_theta_over_pi=str(-total/192),
                scope='Grouped bare short three-form self-energy (all physical and directed commuting FP constituents). The long line consists of exactly two form/gravitino switches dressed by every tree and metric frame contact carrying one external spinor per switch. All seven labelled bosons are distributed over these two switches. Both orderings and three assignments of long-line role are included. The signed action result includes the theta symmetry factor -1/12 and the two Pauli ratios (-1/4)^2. Strict ambient contraction vanishes at total charge -2. The two null singleton transfers vanish after external amputation; the pole of any excluded external coordinate current is at most simple while the integrated symbol is proportional to (p^2)^9.')


def main(verify):
    tic=perf_counter();rows=[list(map(int,z.split())) for z in TRACES.read_bytes().splitlines()]
    res=calculate(rows,json.loads((WORK/'B21-site.json').read_bytes()))
    print(record('two-switch-integral',res,verify),res['nonzero_integrated_allocations'],res['full_action_and_theta_over_pi'],flush=True)
    timing('two-switch-integral',dict(wall_seconds=perf_counter()-tic),verify)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--verify',action='store_true');main(p.parse_args().verify)
