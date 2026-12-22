"""C6.2(k) (track C): rational reconstruction of the class phi from its mod-P representatives at the two primes
(normalised so that the first term in sorted order has coefficient 1).  Writes C0006-phi-rational.json and reports
whether both primes give the same rationals (support and values)."""
import json, math
from fractions import Fraction


def ratrec(a, m):
    a %= m
    r0, r1, s0, s1 = m, a, 0, 1
    B = math.isqrt(m // 2)
    while r1 > B:
        q = r0 // r1
        r0, r1, s0, s1 = r1, r0 - q * r1, s1, s0 - q * s1
    return None if s1 == 0 or abs(s1) > B else Fraction(r1, s1)


if __name__ == '__main__':
    res = {}
    for f, P in (('C0006-phi.json', 1048573), ('C0006-phi-p1200061.json', 1200061)):
        d = json.load(open(f))
        assert d['prime'] == P
        terms = {(tuple(S), tuple(m)): c for S, m, c in d['phi']}
        n0 = pow(terms[sorted(terms)[0]], P - 2, P)
        res[P] = {k: ratrec(c * n0 % P, P) for k, c in terms.items()}
    a, b = res[1048573], res[1200061]
    ok = set(a) == set(b) and all(a[k] is not None and a[k] == b[k] for k in a)
    vals = sorted(set(a.values()))
    out = dict(agree_both_primes=ok, terms=len(a), distinct_values=[str(v) for v in vals],
               convention='phi = sum c * thetat\'^S * prod lambda_m ; thetat\'^j = K[i_j,32-i_j] theta^(32-i_j), '
                          'i_j = 1,3,...,15; S ordered increasing; m = sorted lambda-coordinate multiset',
               phi=[[list(S), list(m), str(a[(S, m)])] for (S, m) in sorted(a)])
    print({k: out[k] for k in ('agree_both_primes', 'terms', 'distinct_values')})
    json.dump(out, open('C0006-phi-rational.json', 'w'), indent=1)
