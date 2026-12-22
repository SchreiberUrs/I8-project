"""Leg and flavour characters for ordered-soft comparisons at fourteen derivatives.

Computes exact flag summands with the Weyl alternant of Sym^n(exterior^q C^s).
The exterior-power conversion includes the leg permutation sign. No graph sums.
"""
from collections import Counter
from functools import cache
from itertools import combinations, permutations
import sys


def transpose(part):
    return tuple(sum(x > j for x in part) for j in range(max(part, default=0)))


def rectangles(total, width, length):
    if length == 0:
        if total == 0:
            yield ()
        return
    smallest = (total + length - 1) // length
    for x in range(smallest, min(total, width) + 1):
        for rest in rectangles(total-x, x, length-1):
            yield (x,) + rest


@cache
def exterior_monomials(s, q):
    return tuple(combinations(range(s), q))


@cache
def symmetric_weight(n, s, q, target):
    if n == 0:
        return int(not any(target))
    if target[-1] < 0 or target[0] > n or sum(target) != n*q:
        return 0
    numerator = 0
    # Newton's recursion in weights, with powers of the qth exterior character.
    for chosen in exterior_monomials(s, q):
        for k in range(1, 1 + min(target[i] for i in chosen)):
            lowered = list(target)
            for i in chosen:
                lowered[i] -= k
            numerator += symmetric_weight(n-k, s, q, tuple(sorted(lowered, reverse=True)))
    multiplicity, rem = divmod(numerator, n)
    assert rem == 0
    return multiplicity


@cache
def shifts(s):
    rho = tuple(reversed(range(s)))
    out = []
    for order in permutations(range(s)):
        sign = (-1)**sum(order[i] > order[j] for i, j in combinations(range(s), 2))
        out.append((tuple(rho[i]-rho[k] for i, k in enumerate(order)), sign))
    return out


def bose_multiplicity(n, s, q, tau):
    top = transpose(tau)
    top += (0,)*(s-len(top))
    coeff = Counter()
    for shift, sign in shifts(s):
        target = tuple(sorted((x+y for x,y in zip(top,shift)), reverse=True))
        if target[-1] >= 0 and target[0] <= n:
            coeff[target] += sign
    return sum(k*symmetric_weight(n,s,q,t) for t,k in coeff.items() if k)


def lr_coefficient(outer, left, right):
    """Littlewood-Richardson tableaux in row reading order."""
    pad = tuple(left) + (0,)*(len(outer)-len(left))
    if len(left)>len(outer) or any(a>b for a,b in zip(pad,outer)):
        return 0
    cells = [(i,j) for i,row in enumerate(outer) for j in reversed(range(pad[i],row))]
    if len(cells)!=sum(right):
        return 0
    placed = {}
    used = [0]*len(right)

    def count(k):
        if k == len(cells):
            return 1
        i,j = cells[k]
        total = 0
        for v,limit in enumerate(right):
            if used[v] >= limit or (v and used[v] >= used[v-1]):
                continue
            if (i,j+1) in placed and v > placed[i,j+1]:
                continue
            if (i-1,j) in placed and v <= placed[i-1,j]:
                continue
            placed[i,j] = v
            used[v] += 1
            total += count(k+1)
            used[v] -= 1
            del placed[i,j]
        return total

    return count(0)


def spin_six_invariants(lam):
    """Restriction to SU4 on 4 + 4*, with left RR parity retained."""
    mu = transpose(lam)
    total = sum(mu)
    eigencount = Counter()
    for left_size in range(total+1):
        if (total - 2*left_size) % 4:
            continue
        shift = (total - 2*left_size) // 4
        for left in rectangles(left_size, max(mu,default=0), 4):
            right = tuple(x+shift for x in left)
            if min(right,default=0)<0:
                continue
            v = lr_coefficient(mu, tuple(x for x in left if x), tuple(x for x in right if x))
            eigencount[left_size % 2] += v
    return eigencount[0], eigencount[1]

def sectors(n, spread):
    m = n-4
    for q in range(1,spread):
        for rho in rectangles(q*n-2*spread, spread, m):
            tau = (spread,spread) + rho + (0,0)
            lam = tuple(4-q+x for x in rho)
            if any(x<0 or x>8 for x in lam):
                continue
            mu = transpose(lam)
            mu += (0,)*(8-len(mu))
            dynkin = tuple(x-y for x,y in zip(mu,mu[1:]))
            mult = bose_multiplicity(n,spread,q,tau)
            assert mult >= 0
            if mult:
                yield q, tau, dynkin, mult



def check_trivector_hilbert(last=16):
    """Independent Weyl dimension check of the five Cartan generators."""
    from math import comb, prod
    from fractions import Fraction
    weights = [(1,(1,1,1,0,0,0)), (2,(2,1,1,1,1,0)),
               (3,(2,2,2,1,1,1)), (4,(2,2,2,2,2,2)),
               (4,(3,3,2,2,1,1))]
    def dim(weight):
        return prod(Fraction(weight[i]-weight[j]+j-i,j-i)
                    for i,j in combinations(range(6),2))
    terms = Counter({(0,(0,)*6): 1})
    for degree, weight in weights:
        new = Counter()
        for (n, top), number in terms.items():
            for k in range((last-n)//degree + 1):
                highest = tuple(a+k*b for a,b in zip(top,weight))
                new[n+k*degree,highest] += number
        terms = new
    dimensions = Counter()
    for (n,highest), number in terms.items():
        assert highest[5] == n - highest[0]
        dimensions[n] += number * dim(highest)
    assert all(dimensions[n] == comb(n+19,19) for n in range(last+1))
    print("Trivector Cartan-Hilbert check through",last,"last dimension",int(dimensions[last]))

if __name__ == "__main__":
    check_trivector_hilbert()
    for n in (int(v) for v in (sys.argv[1:] or [5,6,7])):
        result = list(sectors(n,6))
        print("arity",n,"nonzero Bose types",len(result))
        for q, tau, dynkin, multiplicity in result:
            print(" q",q,"leg",tau,"flavour","".join(map(str,dynkin)),"copies",multiplicity, "Spin6 even/odd",
                  spin_six_invariants(tuple(4-q+x for x in tau[2:-2])))
