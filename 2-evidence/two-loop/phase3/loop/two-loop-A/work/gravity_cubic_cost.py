"""Count off-shell Einstein cubic numerator monomials with rank-one test tensors."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import permutations, product
import json


def christoffel(a, b, c, leg):
    p, u = 'p'+str(leg), 'u'+str(leg)
    return [(1, {a:p, b:u, c:u}), (1, {a:u, b:p, c:u}), (-1, {a:u, b:u, c:p})]


def pair(a, b):
    return tuple(sorted((a,b)))


def cubic():
    terms = defaultdict(F)
    metrics = [('m','n'), ('a','r'), ('b','s')]
    generated = 0
    for i,j,k in permutations((1,2,3)):
        uk = 'u'+str(k)
        for sign, first, second in [(1,'mbr','nas'), (-1,'mnr','abs')]:
            for (l,t), (v,w) in product(christoffel(*first, i), christoffel(*second, j)):
                slots = t | w
                assert len(slots) == 6
                for place in range(4):
                    factors = [pair(uk,uk)] if place == 3 else []
                    c = F(sign*l*v, 4) * (F(1,2) if place == 3 else -1)
                    for pos,(a,b) in enumerate(metrics):
                        if pos == place:
                            factors += [pair(slots[a],uk), pair(slots[b],uk)]
                        else:
                            factors += [pair(slots[a],slots[b])]
                    terms[tuple(sorted(factors))] += c
                    generated += 1
    return generated, {k:v for k,v in terms.items() if v}


def conserved(terms):
    answer = defaultdict(F)
    for monomial, coeff in terms.items():
        expanded = [((), coeff)]
        for a,b in monomial:
            options = [[(x,1)] if x != 'p3' else [('p1',-1),('p2',-1)] for x in (a,b)]
            expanded = [(m+(pair(d,e),), c*f*g) for m,c in expanded
                        for (d,f),(e,g) in product(*options)]
        for m,c in expanded:
            answer[tuple(sorted(m))] += c
    return {m:c for m,c in answer.items() if c}


def cubic_index_check(polarizations, momenta):
    # Direct finite index sum in Euclidean 3-space, off shell.
    from math import prod
    dimension = len(momenta[0])
    axes = range(dimension)
    total = F(0)
    def gamma(p,u,a,b,c):
        return F(p[a]*u[b]*u[c] + p[b]*u[a]*u[c] - p[c]*u[a]*u[b],2)
    for i,j,k in permutations(range(3)):
        pi,pj = momenta[i],momenta[j]
        ui,uj,uk = polarizations[i],polarizations[j],polarizations[k]
        for m,n,a,r,b,s in product(axes, repeat=6):
            metrics = ((m,n),(a,r),(b,s))
            delta = [int(d==e) for d,e in metrics]
            varied = F(sum(x*x for x in uk),2)*prod(delta)
            varied -= sum(uk[d]*uk[e]*prod(delta[t] for t in range(3) if t!=v)
                          for v,(d,e) in enumerate(metrics))
            if varied:
                total += varied*(gamma(pi,ui,m,b,r)*gamma(pj,uj,n,a,s)
                                 - gamma(pi,ui,m,n,r)*gamma(pj,uj,a,b,s))
    return total


def main():
    from math import prod
    raw, polynomial = cubic()
    reduced = conserved(polynomial)
    mom = [(1,2,3),(2,-1,0),(-3,-1,-3)]
    pol = [(1,-2,3),(3,1,0),(-2,0,1)]
    data = {'p'+str(i):v for i,v in enumerate(mom,1)}
    data.update({'u'+str(i):v for i,v in enumerate(pol,1)})
    def evaluate(terms):
        return sum(c * prod(sum(v*w for v,w in zip(data[a],data[b])) for a,b in m)
                   for m,c in terms.items())
    reference = cubic_index_check(pol,mom)
    assert evaluate(polynomial) == evaluate(reduced) == reference != 0
    print(json.dumps(dict(original_terms=raw,
                          monomials_before_momentum_conservation=len(polynomial),
                          monomials_after_momentum_conservation=len(reduced),
                          direct_off_shell_fixture=str(reference),
                          ten_leg_naive_bound=len(polynomial)**12 * 3**13,
                          numerator=[dict(pairs=m, coefficient=str(c)) for m,c in sorted(polynomial.items())]),
                     indent=2))


if __name__ == '__main__':
    main()
