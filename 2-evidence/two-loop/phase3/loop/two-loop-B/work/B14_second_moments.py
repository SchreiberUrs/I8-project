"""Exact log-hard Taylor moments on the second circle and a common-source benchmark."""
from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path
from time import process_time_ns
import argparse
import json

from B14_price import closes, joins
from B14_ward_blocks import lower_bracket
from B14_four_vacua import certificate as four_vacua, clifford


def pole(r,k):
    # In ten-dimensional (4*pi)^-5 units after dividing the tower by 2*pi*rho.
    return Q(factorial(2*k),4**k*factorial(k)*2**r*factorial(4+r+k))


def harmonic(n):
    return sum((Q(1,d) for d in range(1,n+1)),Q(0))


def circle_finite_difference(k):
    return 2*harmonic(2*k)-harmonic(k)


def certificate():
    from numpy import diag, array_equal
    t = process_time_ns()
    for r in range(12):
        for k in range(12):
            compact_pairings = factorial(2*k)//(2**k*factorial(k))
            ambient = Q(compact_pairings,2**(r+k)*factorial(4+r+k))
            assert pole(r,k) == ambient
            assert circle_finite_difference(k) == sum((Q(2,2*j+1) for j in range(k)),Q(0))
    # Unshifted massive bubble, expanded before the tensor angular sum, versus Feynman parameters.
    terms = []
    for s in range(4):
        wick = factorial(2*s)//(2**s*factorial(s))
        terms.append((-1)**(3+s)*comb(3+s,2*s)*4**s*wick*pole(s,0))
    integral = Q(-factorial(3),factorial(7))
    assert sum(terms) == integral == Q(-1,840)
    P2 = 4
    common = lower_bracket()
    n10 = Q(common['ordinary_source_scalar_loop_mean_D10'])
    slope = Q(common['d_mean_dD'])
    crossing = -Q(1,2)*P2**3*integral
    assert crossing*n10 == Q(common['single_profile_bracket_pole_and_scale_log_coefficient'])
    assert -2*crossing*slope == Q(common['tensor_evanescent_finite'])
    # In the exterior-algebra basis 2g is integral. Compare generators after clearing denominators.
    C = clifford()
    twice_g = diag([4 if i&1 else 1 for i in range(32)])
    assert array_equal(twice_g@C[0],4*C[0]@twice_g)
    assert array_equal(4*twice_g@C[5],C[5]@twice_g)
    for j in (1,2,3,4,6,7,8,9):
        assert array_equal(twice_g@C[j],C[j]@twice_g)
    vc = four_vacua()
    assert abs(vc['stacked_integer_minor']) == 2**32
    return {'moment_indices_tested':[12,12],
            'circle_finite_minus_k0_in_residue_units':[str(circle_finite_difference(k)) for k in range(8)],
            'unshifted_scalar_terms':[str(x) for x in terms],
            'scalar_P6_KK_pole':str(integral), 'same_source_lower_pole':str(crossing*n10),
            'same_source_evanescent_finite':str(-2*crossing*slope),
            'normal_split_boost_vector_eigenvalues':['4','1/4'],
            'four_vacuum_creation_minor':vc['stacked_integer_minor'],
            'example_even_normal_harmonic':{'+4':1,'-4':1,'-2':0},
            'largest_second_circle_labels':11,'inserted_vertex_slots':13,
            'joins_at_eleven_labels':joins(11,3),'terminal_contractions':closes(11,3),
            'CPU_ns':process_time_ns()-t}


if __name__ == '__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--verify',action='store_true')
    args=parser.parse_args()
    z=certificate()
    path=Path(__file__).resolve().with_name('B14-second-moments.json')
    if args.verify:
        expected=json.loads(path.read_bytes())
        assert {k:v for k,v in z.items() if k!='CPU_ns'} == {k:v for k,v in expected.items() if k!='CPU_ns'}
        print('Second-circle moment, sourced benchmark and spin lift verified.',flush=True)
    else:
        path.write_bytes((json.dumps(z,indent=2,sort_keys=True)+'\n').encode())
        print(json.dumps(z),flush=True)
