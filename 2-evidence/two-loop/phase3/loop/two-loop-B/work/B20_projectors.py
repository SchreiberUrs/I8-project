"""Rank-two normal projector and Gram tests for the two-loop plane scheme."""
import argparse
from fractions import Fraction as F
from pathlib import Path
import json

WORK = Path(__file__).resolve().parent


def coeffs(n, r):
    r = F(r)
    beta = r*(n-r)/(n*(n-1)*(n+2))
    return (r*r/n-2*beta)/n, beta


def first(poly):
    """Derivative at zero for a polynomial of degree at most two."""
    return (poly(1)-poly(-1))/2


def study(n):
    alpha, beta = (first(lambda r: coeffs(n, r)[j]) for j in (0, 1))
    assert alpha == -F(2, n*(n-1)*(n+2))
    assert beta == F(1, (n-1)*(n+2))
    assert n*alpha + 2*beta == 0
    assert alpha + (n+1)*beta == F(1, n)
    sphere = F(1, n*(n+2))
    shifted = (alpha-sphere, beta-sphere)
    assert shifted == (-F(n+1, n*(n-1)*(n+2)), F(1, n*(n-1)*(n+2)))
    assert n*shifted[0]+2*shifted[1] == -F(1, n)
    assert shifted[0]+(n+1)*shifted[1] == 0
    # With independent loop covariances one and orthogonal external normal axes,
    # subtract the product of the two one-loop second moments.
    cross = lambda rho: coeffs(n, n-rho)[0] - (1-F(rho, n))**2
    same = lambda rho: cross(rho) + 2*coeffs(n, n-rho)[1]
    assert first(cross) == -2*beta/n
    assert first(same) == 2*beta*(1-F(1,n))
    # The oriented area of the first two coordinates has expected squared area
    # 2*(a-b) for independent unit loop covariances (full measure convention).
    area = lambda rho: 2*(coeffs(n,n-rho)[0]-coeffs(n,n-rho)[1])
    assert all(area(rho) == F(2*(n-rho)*(n-rho-1),n*(n-1)) for rho in (-1,0,1,2))
    return dict(normal_dimension=n, alpha_prime=str(alpha), beta_prime=str(beta),
                after_subtracting_single_direction=list(map(str,shifted)),
                product_mismatch_per_rho=[str(first(cross)), str(first(same))],
                ambient_minus_plane_area_per_epsilon=str(-2*first(area)))


def evidence():
    values = [study(n) for n in range(2,12)]
    # For an actual 2x2 idempotent Q, e3(Q) is identically zero. For a formal
    # projector of trace r, Newton's identity gives r(r-1)(r-2)/6 instead.
    e3 = lambda r: F(r*(r-1)*(r-2),6)
    assert [e3(r) for r in (0,1,2)] == [0,0,0]
    derivative_at_zero = (8*(e3(1)-e3(-1))-(e3(2)-e3(-2)))/12
    assert derivative_at_zero == F(1,3)
    assert values[0]['ambient_minus_plane_area_per_epsilon'] == '6'
    return dict(values=values, nonexistent_unrestricted_third_exterior_projector_per_rho='1/3',
                two_vector_wishart_area='nu*(nu-1)*det(K)',
                area_derivative_at_two_per_epsilon='6*det(K)')


def record(stem, data, verify):
    path = WORK/(stem+'.json')
    if verify:
        assert json.loads(path.read_bytes()) == data, path.name
    elif path.exists():
        assert json.loads(path.read_bytes()) == data, path.name
    else:
        path.write_text(json.dumps(data,indent=2,sort_keys=True)+'\n',encoding='utf-8')


if __name__ == '__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--verify',action='store_true')
    result=evidence()
    record('B20-projectors',result,parser.parse_args().verify)
    print(result['values'][0])

