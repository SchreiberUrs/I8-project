"""Direct normal jet for the closed generator and the polynomial exact scalar.
The 23 pinned/remaining theta rows at a compact flag reduce to eight 9-minors.
All contractions use Z, Q or finite exterior algebras.
"""
import json
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial, prod
from E0001_cubic import AXES, determinant, gamma, lower_bivector, bivector, pairing, spinor, unit
from A0016_geometry import PAIR_SIGNS

MIXED = [0]*6 + [1430,8008,24024,50160,79860,100320,99528,75504,40040,11440]
METRIC = [1]*5 + [-1]*5 + [1]
FULL = (1 << 10) - 1


def permutation_sign(seq):
    return (-1)**sum(a>b for i,a in enumerate(seq) for b in seq[i+1:])


def fixed_chart():
    # e0 is the spin line, e7 its opposite in the Spin(7) fibre. The 15
    # horizontal generators lift the usual Hom(U,V7) plus det(U*) chart.
    base = [(i,j) for i in (3,4) for j in (0,1,2,5,6,7,10)] + [(3,4)]
    options = []
    for i,j in base:
        row = []
        for direction in (0,7):
            vec = gamma(i,gamma(j,unit(direction)))
            for col,val in enumerate(vec):
                if val:
                    row.append((col,val,int(direction == 7)))
        options.append(row)
    for rows in product(*options):
        occupied = [7,0,1,2,3,4,5,6]+[r[0] for r in rows]
        assert len(set(occupied)) == 23
        slots = tuple(i for i in range(32) if i not in occupied)
        sign = prod(r[1] for r in rows)*permutation_sign(occupied+list(slots))
        ell = sum(r[2] for r in rows)-6
        yield ell, sign, slots


def berkovits_top(t, slots):
    z = spinor(0,7,t)
    lower = lower_bivector(bivector(z))
    i,j = next((i,j) for i,j in combinations(AXES,2) if lower[i][j])
    ell = [[pairing(z,gamma(a,unit(v))) for v in slots] for a in AXES if a not in (i,j)]
    return Q((-1)**(i+j-1)*determinant(ell),lower[i][j])


def polynomial_from_samples(values):
    # Interpolate at distinct nodes 1,...,n in the ordinary monomial basis.
    result = [Q(0)]*len(values)
    for j,value in enumerate(values,1):
        p = [Q(1)]
        for k in range(1,len(values)+1):
            if k == j:
                continue
            next_p = [Q(0)]*(len(p)+1)
            for a,c in enumerate(p):
                next_p[a] -= k*c/(j-k)
                next_p[a+1] += c/(j-k)
            p = next_p
        for a,c in enumerate(p):
            result[a] += value*c
    return result


@lru_cache(None)
def gamma_blade(indices, slot):
    # Orthogonal Clifford generators c_i+a_i, c_i-a_i and parity.
    # All act by signed permutations. Indices are distinct and ordered.
    sign = 1
    for i in reversed(indices):
        if i == 10:
            sign *= (-1)**slot.bit_count()
        else:
            bit = 1 << (i % 5)
            sign *= (-1)**(slot & (bit-1)).bit_count()
            if i >= 5 and slot & bit:
                sign *= -1
            slot ^= bit
    return slot,sign


def bilinear(indices,left,right):
    pos, sign = gamma_blade(indices,right)
    return PAIR_SIGNS[left]*sign if pos == (31 ^ left) else 0


@lru_cache(None)
def join_sign(a,b):
    sign = 1
    while a:
        bit = a & -a
        sign *= (-1)**(b & (bit-1)).bit_count()
        a -= bit
    return sign


def add(out, term, scale=1):
    for k,x in term.items():
        out[k] = out.get(k,0) + scale*x


def wedge(a,b):
    out = {}
    for u,x in a.items():
        for v,y in b.items():
            if not u & v:
                mask = u | v
                out[mask] = out.get(mask,0) + join_sign(u,v)*x*y
    return {k:v for k,v in out.items() if v}


def scalar_z(slots):
    # Cederwall (2.9): a fully antisymmetric 5-index contraction is split
    # into ij and klm. The printed ij and jkl repeat j and leave m free.
    # We use the scalar contraction selected by (02002); the overall scale
    # is immaterial, while every component of the exact input is retained.
    @lru_cache(None)
    def two_form(sorted_indices):
        return {(1<<a) | (1<<b): val for a,b in combinations(range(10),2)
                if (val := bilinear(sorted_indices,slots[a],slots[b])
                     - bilinear(sorted_indices,slots[b],slots[a]))}

    def form(indices):
        if len(set(indices)) != len(indices):
            return {}
        sign = permutation_sign(indices)
        return {k:sign*v for k,v in two_form(tuple(sorted(indices))).items()}

    def metric(indices):
        return prod(METRIC[i] for i in indices)

    m2 = {}
    for ij in combinations(AXES,2):
        assert not bilinear(ij,0,0) and not bilinear(ij,7,7)
        value = bilinear(ij,0,7) + bilinear(ij,7,0)
        if value:
            m2[ij] = value
    currents = []
    for p in AXES:
        row = {}
        for ij,val in m2.items():
            inds = ij + (p,)
            add(row,form(inds),val*metric(inds))
        currents.append({k:x for k,x in row.items() if x})

    @lru_cache(None)
    def four_form(indices):
        result = {}
        for p,row in enumerate(currents):
            if row:
                add(result,wedge(row,form(indices+(p,))),metric(indices))
        return {k:v for k,v in result.items() if v}

    theta2 = two_form(())
    coeff = [0,0,0]
    for five in combinations(AXES,5):
        weights = [bilinear(five,0,0), bilinear(five,0,7)+bilinear(five,7,0), bilinear(five,7,7)]
        if not any(weights):
            continue
        value = 0
        for ij in combinations(five,2):
            klm = tuple(i for i in five if i not in ij)
            a,b = four_form(ij),four_form(klm)
            if a and b:
                value += permutation_sign(ij+klm)*wedge(wedge(a,b),theta2).get(FULL,0)
        for k in range(3):
            coeff[k] += weights[k]*value
    return coeff


def exact_top(slots):
    # q0 Z is Z(lambda,...). Both bivectors are linear in t in this frame.
    coeff = [0]*8
    for direction,shift in [(0,0),(7,1)]:
        for k,v in enumerate(scalar_z((direction,)+slots)):
            coeff[2+k+shift] += v
    return coeff


def integrate(rows):
    by_j = []
    for j in range(16):
        # x^j is converted to the geometric-series coefficient by j!.
        # Integrating |w|^(42-2j) e^(-|w|^2) on the complex line gives (21-j)!.
        v = sum(sign*p[2+ell]*comb(9-ell,j-6-ell) for ell,sign,p in rows if j>=6+ell)
        by_j.append(Q(v*factorial(j)*factorial(21-j),2**(j+1)))
    return by_j


def main():
    closed, exact, examples = [],[],[]
    for ell, sign, slots in fixed_chart():
        top = polynomial_from_samples([berkovits_top(t,slots) for t in range(1,9)])
        assert sum(c*9**k for k,c in enumerate(top)) == berkovits_top(9,slots)
        p0 = exact_top(slots)
        examples.append(dict(extra_inverse_powers=ell,orientation=sign,theta_slots=list(slots),
            selected_top=str(top[2+ell]),selected_exact=p0[2+ell]))
        closed.append((ell,sign,top))
        exact.append((ell,sign,p0))
    a,b = integrate(closed),integrate(exact)
    target = [Q(v,2**(j+1)) for j,v in enumerate(MIXED)]
    normalization = sum(a)/sum(target)
    assert normalization and all(u==normalization*v for u,v in zip(a,target))
    assert any(r['selected_exact'] for r in examples)
    assert sum(b) == 0
    print(json.dumps(dict(fixed_flag_terms=examples,
          positive_normalized=str(sum(a)/(normalization*220)),
          exact_by_degree_over_bulk=[str(x/(normalization*220)) for x in b],
          exact_normalized=str(sum(b)/(normalization*220)),flag_density_factor=str(normalization)), indent=2))


if __name__ == "__main__":
    main()
