"""Strict source corner in complex D=11, using rational Clifford and exterior algebra."""
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import permutations
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
INPUTS = {
    "loop/two-loop-B/work/B14-input.md": "6c1157559b89408ecb09d80f4c65200744e1f6b470eb13662717d148128fbf2d",
    "loop/two-loop-C/outbox/REPORT-C-0001.md": "8b70b8bd17d69fb9cf61a2f658c3a3f8a00cebc29aa67e23f27ad6b372a1ab99",
    "work/two-loop-strategy/TWO-LOOP-PROOFS.md": "2c391439af2d3dbf538657d4b4d916542035e412bd54de8e266a4d4df3ca7e7b",
}


def dot(i, j):
    return int(i % 5 == j % 5 and i // 5 != j // 5)


def gamma(i, spin):
    bit = 1 << (i % 5)
    result = {}
    for mask, value in spin.items():
        if bool(mask & bit) == (i >= 5):
            sign = (-1)**((mask & (bit-1)).bit_count())
            result[mask ^ bit] = value*sign*(2 if i >= 5 else 1)
    return result


def word(indices, spin):
    for i in reversed(indices):
        spin = gamma(i, spin)
    return spin


def add(*terms):
    out = defaultdict(Q)
    for weight, spin in terms:
        for mask, value in spin.items():
            out[mask] += weight*value
    return {k: v for k, v in out.items() if v}


def antisym(indices, spin):
    n = len(indices)
    if len(set(indices)) < n:
        return {}
    orders = list(permutations(range(n)))
    def sign(order):
        return (-1)**sum(x > y for i, x in enumerate(order) for y in order[i+1:])
    return add(*[(Q(sign(order), len(orders)), word([indices[i] for i in order], spin))
                 for order in orders])


def inner(v, blade):
    return [((-1)**i*dot(v, leg), blade[:i]+blade[i+1:])
            for i, leg in enumerate(blade) if dot(v, leg)]


def tv(v, blade, spin, method):
    contraction = add(*[(sgn, antisym(sub, spin)) for sgn, sub in inner(v, blade)])
    if method == "five-plus-three":
        return add((Q(1,12), antisym((v,)+blade, spin)), (-Q(1,6), contraction))
    return add((Q(1,12), gamma(v, antisym(blade, spin))), (-Q(1,4), contraction))


def row(spin):
    return spin.get(1, 0)-spin.get(2, 0)


def shear_term(first, second, v, blade, spin, method):
    # delta e_mu^a=first_mu second^a. Vary the output coframe and each inverse frame.
    terms = [(dot(v, first), tv(second, blade, spin, method))]
    for j, leg in enumerate(blade):
        terms.append((-dot(second, leg), tv(v, blade[:j]+(first,)+blade[j+1:], spin, method)))
    return add(*terms)


def main():
    for filename, expected in INPUTS.items():
        assert sha256((ROOT/filename).read_bytes()).hexdigest() == expected
    p, k, v, X = 0, 1, 2, 6
    A = (7, 8, 9)
    xi = {24: 1}
    F = (k,)+A
    P = (p,)+A
    assert not any(dot(k, j) for j in A)
    assert not any(dot(x, y) for x in (k, p, v) for y in (k, p, v))
    assert dot(p, X) == 0 and dot(k, X) == 1
    for mask in range(32):
        m = {mask: 1}
        assert row(gamma(k, m))+row(gamma(p, m)) == 0
        assert row(gamma(v, m)) == 0
        for i in range(10):
            for j in range(i,10):
                assert add((1, word((i,j),m)), (1,word((j,i),m))) == add((2*dot(i,j),m))
    for method in ("five-plus-three", "product-plus-contraction"):
        for vtest in range(10):
            for mask in range(32):
                m = {mask: 1}
                for blade in (P, F):
                    assert tv(vtest,blade,m,method) == tv(vtest,blade,m,"product-plus-contraction")
        out = shear_term(p,X,v,F,xi,method)
        reverse = shear_term(X,p,v,F,xi,method)
        assert row(out) == 1 and row(reverse) == 0
        assert row(tv(v,F,xi,method)) == 1 and row(tv(v,P,xi,method)) == -1
        # Exact frame E=I+t p (x) X, E inverse=I-t p (x) X.
        # Here the only transformed slot is k -> k-tp, and v.E=v.
        for t in (-3,-1,0,1,7):
            pulled = add((1,tv(v,F,xi,method)),(-t,tv(v,P,xi,method)))
            assert pulled == add((1,tv(v,F,xi,method)),(t,out))
        print(method, "pure-frame=", row(out), "symmetric-frame=", Q(row(out)+row(reverse),2),
              "potential-Lie-variation=", row(add((1,tv(v,F,xi,method)),(1,tv(v,P,xi,method)))))


if __name__ == "__main__":
    main()
