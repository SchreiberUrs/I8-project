"""Rational tests of Gram descent at a simple null divisor in eleven dimensions."""
from fractions import Fraction as Q
from itertools import product
from math import factorial


def inner(x, y):
    # Witt pair v,u followed by nine orthogonal Cartesian directions.
    return x[0]*y[1] + x[1]*y[0] + sum(a*b for a,b in zip(x[2:],y[2:],strict=True))


def basis(i):
    return tuple(Q(j == i) for j in range(11))


def add(x, y, scale=1):
    return tuple(a+scale*b for a,b in zip(x,y,strict=True))


def normal_pair(c, t, x, y):
    d = 11-c
    tangent_null = add(basis(0),basis(1),t)
    regular_tangent = sum(x[j]*y[j] for j in range(2,d+1))
    return (inner(x,y)-regular_tangent
            - inner(x,tangent_null)*inner(y,tangent_null)/(2*t))


def weight(index):
    return int(index == 0)-int(index == 1)


def check_boost():
    for c in (2,3,4,5):
        d = 11-c
        v,u = basis(0),basis(1)
        samples = (0,1,2,d+1)
        for rho in (Q(2,3),Q(-3,5),Q(7,4)):
            t = rho*rho
            moving = add(basis(2),add(v,u,t),3)
            regular = add(basis(2),add(v,u),3*rho)
            for i,j,k in product(samples,repeat=3):
                a,b,h = map(basis,(i,j,k))
                moved = normal_pair(c,t,a,b)*inner(moving,h)
                fixed = normal_pair(c,Q(1),a,b)*inner(regular,h)
                assert moved == rho**sum(map(weight,(i,j,k)))*fixed
            for m in range(1,17):
                # m symmetric external tensors, all u tensor u. This attains the bound.
                assert normal_pair(c,t,u,u)**m == (-Q(1,2)/t)**m
        # Conservation can be imposed in the regular chart before coefficient extraction.
        q = (basis(2),basis(3),add(tuple(-x for x in basis(2)),basis(3),-1))
        amplitudes = (2,-3,1)
        momenta = [add(qi,add(v,u),ai*Q(5,7)) for qi,ai in zip(q,amplitudes,strict=True)]
        assert all(sum(col) == 0 for col in zip(*momenta,strict=True))
        # Two-term model with differential det(P^T P). Here the chart has det=2t.
        # Its local plane primitive is the normal projector trace on u tensor u.
        for t in (Q(1,7),Q(-2,5),Q(4)):
            primitive = normal_pair(c,t,u,u)
            source = 2*t*primitive
            assert source == -1
            assert -2*t*primitive == -source == 1
    print("Null boosts agree at four codimensions on all weight triples and 16 sharp pole orders.")
    print("Transposed null calibration gives z=-2 and target one in the determinant model.")


def rising(x, n):
    ans = Q(1)
    for k in range(n):
        ans *= x+k
    return ans


def top_hypergeometric():
    # Dimension derivative of the projected Gaussian moment with rank-one external Gram.
    # Multiply the independent tangential factor exp(-x) before taking the coefficient.
    for c in (2,3,4,5):
        a = Q(c,2)
        for h in range(1,19):
            direct = Q(0)
            for k in range(1,h+1):
                slope = sum(1/(a+j) for j in range(k))
                direct += Q((-1)**(h-k),factorial(k)*factorial(h-k))*slope
            predicted = Q((-1)**(h+1),h)/rising(a,h)
            assert direct == predicted
    print("All top rank-one normal residues agree through 18 pairs at four codimensions.")


def check_recoil_sampling():
    for parity in (0,1):
        length = (20-parity)//2+1
        nodes = [i*i for i in range(1,length+1)]
        for prime in (1009,65537):
            assert len({x % prime for x in nodes}) == length
        basis_polynomials = []
        for pivot in nodes:
            polynomial = [Q(1)]
            for other in nodes:
                if other == pivot:
                    continue
                result = [Q(0)]*(len(polynomial)+1)
                for j, coefficient in enumerate(polynomial):
                    result[j] -= other*coefficient/(pivot-other)
                    result[j+1] += coefficient/(pivot-other)
                polynomial = result
            basis_polynomials.append(polynomial)
        for k in range(length):
            recovered = [sum(node**k*poly[j] for node,poly in zip(nodes,basis_polynomials,strict=True))
                         for j in range(length)]
            assert recovered == [int(j == k) for j in range(length)]
    print("Every recoil coefficient through raw degree 20 reconstructed from 11 even or 10 odd samples.")


if __name__ == "__main__":
    check_recoil_sampling()
    check_boost()
    top_hypergeometric()

