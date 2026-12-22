import numpy as np
from fractions import Fraction
from rs_prop import G, D, slash, big, g3, basis, p, p2, ps, names
def Kxi(xi):
    return big(lambda mu, rho: sum(g3(mu, nu, rho)*p[nu] for nu in range(D)) + xi*G[mu] @ ps @ G[rho])
A = np.array([basis[n].flatten() for n in names]).T
for xi in [Fraction(-1,2), Fraction(-1,9), Fraction(1,9), Fraction(-2,9), Fraction(-1,4), Fraction(-1,18), Fraction(-9,2), Fraction(1,2), Fraction(-1,3), Fraction(-1,10)]:
    try:
        S = np.linalg.inv(Kxi(float(xi)))
    except np.linalg.LinAlgError:
        print(xi, 'singular'); continue
    c, *_ = np.linalg.lstsq(A, (S*p2).flatten(), rcond=None)
    print(xi, [Fraction(x.real).limit_denominator(2000) for x in c], 'res %.1e' % np.abs(A @ c - (S*p2).flatten()).max())
