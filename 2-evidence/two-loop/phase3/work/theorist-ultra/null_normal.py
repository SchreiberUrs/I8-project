"""A degenerating transverse determinant regulator and its exact null-component moments."""
from fractions import Fraction as Q
from math import comb, factorial, prod


def poch(s,n):
    return prod(s+k for k in range(n))


def pref(m,tau,r):
    return Q(factorial(2*m),factorial(m)**2)*(Q(-r,4*tau))**m


def direct(m,s,tau,r):
    # Split a null tester into orthogonal positive and negative squared lengths.
    # The two-dimensional normal radial density is tilted by |x|^(2s).
    value=Q(0)
    for j in range(m+1):
        norm=Q(factorial(2*j),4**j*factorial(j)**2)*poch(1+s,j)*(Q(r,tau))**j
        tang=Q(factorial(2*(m-j)),4**(m-j)*factorial(m-j))*(-Q(r,tau))**(m-j)
        value+=comb(2*m,2*j)*norm*tang
    return value


def main():
    for tau,r in ((Q(1),Q(1)),(Q(2,9),Q(11,7)),(Q(3,11),Q(4,5))):
        for m in range(1,11):
            for s in (Q(0),Q(1,4),Q(-1,8),Q(3),Q(7,2)):
                assert direct(m,s,tau,r)==pref(m,tau,r)*poch(-s,m)
            # Polynomial of degree m in the tilt. Differentiate by interpolation.
            nodes=list(range(m+1))
            deriv=Q(0)
            for k in nodes[1:]:
                w=Q(1,k)*prod(Q(-j,k-j) for j in nodes[1:] if j!=k)
                deriv+=w*direct(m,k,tau,r)
            expected=Q((-1)**(m+1)*factorial(2*m),m*factorial(m))*(r/(4*tau))**m
            assert deriv==expected
    print("unit-scale first tilt derivatives",
          [Q((-1)**(m+1)*factorial(2*m),m*factorial(m)*4**m) for m in range(1,7)])


if __name__=="__main__":
    main()
