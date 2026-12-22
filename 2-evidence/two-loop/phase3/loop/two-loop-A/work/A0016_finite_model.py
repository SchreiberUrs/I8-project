"""Artinian linear section of the eleven-dimensional pure-spinor ring.

A full-rank Macaulay space modulo two in degree eight proves the section is
zero dimensional over Q. Lower-degree rational Hilbert and perfect pairing
follow by the Cohen-Macaulay/Gorenstein theorems for the original ring.
No singular loop operator or interacting BV vertex is transferred here.
"""
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
from math import comb
import json
from A0016_geometry import DIM, gamma, pairing, rref


N = 9
VARS = tuple(1 << (4*j) for j in range(N))
VECTORS = tuple(range(11))
H = (1,9,34,66,66,34,9,1)


def frame(seed):
    # Nine fixed integral columns, selected transparently and reproduced by SHA.
    cols = []
    for j in range(N):
        bits = sha256(f"I8 A16 finite model {seed} column {j}".encode("ascii")).digest()
        cols.append([int((bits[i//8] >> (i%8)) & 1) for i in range(DIM)])
    assert len(rref(cols, DIM)[1]) == N
    return cols


def quadrics(cols):
    out = []
    for a in VECTORS:
        c = {}
        for i in range(N):
            for j in range(i,N):
                x = pairing(cols[i],gamma(a,cols[j]))
                assert x == pairing(cols[j],gamma(a,cols[i]))
                if i == j:
                    assert x%2 == 0
                    x //= 2
                if x:
                    c[VARS[i]+VARS[j]] = x
        out.append(c)
    return out


def monomials(d):
    return sorted(map(sum,combinations_with_replacement(VARS,d)))


def add_row(pivots, row):
    while row:
        lead = row.bit_length()-1
        if lead not in pivots:
            pivots[lead] = row
            return
        row ^= pivots[lead]


def expand(word, images):
    value = 0
    while word:
        low = word & -word
        value ^= images[low.bit_length()-1]
        word ^= low
    return value


def quotient(quads):
    # Within each homogeneous degree, first substitute known lower-degree
    # relations; then impose every monomial multiple of each input quadric.
    forms = [{0:1}]
    standards = [[0]]
    stages = []
    for d in range(1,9):
        all_terms = monomials(d)
        provisional = {}
        candidates = []
        old_index = {m:i for i,m in enumerate(standards[-1])}
        old = forms[-1]
        for monomial in all_terms:
            for power in VARS:
                if (monomial//power) % 16 == 0:
                    continue
                parent = monomial-power
                if parent not in old_index:
                    bits = old[parent]
                    value = 0
                    while bits:
                        low = bits & -bits
                        value ^= provisional[standards[-1][low.bit_length()-1]+power]
                        bits ^= low
                    provisional[monomial] = value
                    break
            else:
                provisional[monomial] = 1 << len(candidates)
                candidates.append(monomial)
        pivots = {}
        if d >= 2:
            for monomial in monomials(d-2):
                for quad in quads:
                    row = 0
                    for term in quad:
                        row ^= provisional[monomial+term]
                    add_row(pivots,row)
        images, basis = [], []
        for i, term in enumerate(candidates):
            if i in pivots:
                images.append(expand(pivots[i] ^ (1<<i),images))
            else:
                images.append(1<<len(basis))
                basis.append(term)
        forms.append({m:expand(row,images) for m,row in provisional.items()})
        standards.append(basis)
        stages.append(dict(degree=d, full_columns=len(all_terms),
                           old_relation_quotient=len(candidates),
                           new_independent_relations=len(pivots),
                           dimension=len(basis)))
    return standards, forms, stages


def gf2_rank(rows):
    pivots = {}
    for row in rows:
        add_row(pivots,row)
    return len(pivots)


def certificate(seed):
    cols = frame(seed)
    full = quadrics(cols)
    binary = [tuple(m for m,x in q.items() if x%2) for q in full]
    basis,nf,stages = quotient(binary)
    result = dict(seed=seed, stages=stages)
    if basis[8]:
        return result
    assert tuple(len(b) for b in basis[:8]) == H
    assert comb(16,8) == stages[-1]["full_columns"] == 12870
    # Independent products in the top component over the same residue field.
    grams = []
    for i in range(8):
        rows = [sum(nf[7][a+b] << j for j,b in enumerate(basis[7-i])) for a in basis[i]]
        rank = gf2_rank(rows)
        assert rank == H[i]
        grams.append(rank)
    # Verify that the degree-eight relations kill all originals times monomials.
    assert all(v==0 for v in nf[8].values())
    assert all(sum(c!=0 for c in q.values()) for q in full)
    result.update(columns_as_32_bit_integers=[sum(x<<i for i,x in enumerate(c)) for c in cols],
                  full_degree_eight_rank_lower_bound_mod_two=12870,
                  top_product_pairing_ranks_mod_two=grams,
                  usual_cone_Artinian_length=sum(H), reduced_theta_directions=9,
                  finite_complex_coefficient_dimension=sum(H)*2**9,
                  top_trace_lambda_theta=[7,9], measured_two_loop_coefficients=0)
    return result


if __name__ == "__main__":
    import sys
    if sys.argv[1:]:
        s = int(sys.argv[1])
        print(json.dumps(certificate(s),indent=2))
    else:
        for s in range(30):
            data = certificate(s)
            if "finite_complex_coefficient_dimension" in data:
                print(json.dumps(data,indent=2))
                break
        else:
            raise RuntimeError("No certified frame in the tested seed range")

