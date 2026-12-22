"""Exact three-plane little-group filter on candidate six-wave Wilson differences.

The two residual Grassmann rows carry 4 + 4* for IIA and 4 + 4 for IIB
under the Spin(6) spectator. All calculations are over Q; no amplitude or loop graph is used.
"""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations


def action(mask, ops):
    sign = 1
    for creates, index in reversed(ops):
        bit = 1 << index
        if bool(mask & bit) == creates:
            return None, 0
        if (mask & (bit-1)).bit_count() % 2:
            sign = -sign
        mask ^= bit
    return mask, sign


def operator_on_vector(terms, vector):
    result = defaultdict(int)
    for weight, ops in terms:
        for mask, value in vector.items():
            out, sign = action(mask, ops)
            if sign:
                result[out] += weight * sign * value
    return {m:v for m,v in result.items() if v}


def exact_kernel(rows, n):
    pivots = {}
    for raw in rows:
        row = {i:Fraction(x) for i,x in raw.items() if x}
        while row:
            lead = min(row)
            value = row[lead]
            if lead not in pivots:
                pivots[lead] = {i:v/value for i,v in row.items()}
                break
            for i,v in pivots[lead].items():
                row[i] = row.get(i,0) - value*v
                if not row[i]:
                    del row[i]
    basis = []
    for j in sorted(set(range(n))-pivots.keys()):
        vec = {j:Fraction(1)}
        for lead,pivot in sorted(pivots.items(),reverse=True):
            val = -sum(v*vec.get(i,0) for i,v in pivot.items() if i!=lead)
            if val:
                vec[lead]=val
        basis.append(vec)
    return basis


def constraints(generators, basis):
    for terms in generators:
        by_output = defaultdict(dict)
        for i,v in enumerate(basis):
            for m,c in operator_on_vector(terms,v).items():
                by_output[m][i]=c
        yield from by_output.values()


def torus_balanced(m, k, same=False):
    if (m & 255).bit_count()!=k or (m >> 8).bit_count()!=k:
        return False
    differences = []
    for a in range(4):
        differences.append(sum(((m>>(row+a))&1)+(1 if same else -1)*((m>>(row+4+a))&1) for row in (0,8)))
    return len(set(differences))==1


def raising_generators(same=False):
    yield [(1,((True,a),(False,8+a))) for a in range(8)]
    for a in range(3):
        terms = []
        for r in (0,8):
            terms.append((1,((True,r+a),(False,r+a+1))))
            if same:
                terms.append((1,((True,r+4+a),(False,r+4+a+1))))
            else:
                terms.append((-1,((True,r+4+a+1),(False,r+4+a))))
        yield terms


def singlets(k, same=False):
    masks = [sum(1<<i for i in chosen) for chosen in combinations(range(16),2*k)]
    masks = [m for m in masks if torus_balanced(m,k,same)]
    units = [{m:1} for m in masks]
    answer = exact_kernel(constraints(raising_generators(same),units),len(masks))
    return [{masks[i]:v for i,v in row.items()} for row in answer]


def normal_rotation(relative=1,same=False):
    # Acting on a creation basis (4 + 4*) and its contraction duals.
    # On the second ten-dimensional Weyl spinor exchange creation/contraction.
    terms=[]
    for a in (0,8):
        terms += [(1,((True,a),(True,a+1))), (1,((False,a+2),(False,a+3)))]
        terms += [(relative,((same,a+4),(same,a+5))),
                  (relative,((not same,a+6),(not same,a+7)))]
    return terms


def combine(coeff, basis):
    out=defaultdict(Fraction)
    for i,c in coeff.items():
        for m,v in basis[i].items():
            out[m]+=c*v
    return {m:v for m,v in out.items() if v}


def kinematics():
    # A rational three-dimensional six-wave fixture. The last three columns
    # come from applying the orthogonal reflection I-2*ones(3)/3 to the first.
    original = [(1,0),(0,1),(1,3)]
    l = [(3*x,3*y) for x,y in original]
    total = tuple(sum(v) for v in zip(*original))
    l += [(3*x-2*total[0],3*y-2*total[1]) for x,y in original]
    e = (1,1,1,-1,-1,-1)
    for a,b in ((0,0),(0,1),(1,1)):
        assert sum(ei*u[a]*u[b] for ei,u in zip(e,l)) == 0
    def det(i,j):
        return l[i][0]*l[j][1] - l[i][1]*l[j][0]
    s = [[e[i]*e[j]*det(i,j)**2 for j in range(6)] for i in range(6)]
    assert all(s[i][j] for i,j in combinations(range(6),2))
    def perfect(labels):
        if not labels:
            return 1
        i,*rest = labels
        return sum(s[i][j]*perfect([x for x in rest if x!=j]) for j in rest)
    hf = perfect(list(range(6)))
    pair = sum(s[i][j]**3 for i,j in combinations(range(6),2))
    triple = sum((s[i][j]+s[j][k]+s[k][i])**3 for i,j,k in combinations(range(6),3))
    assert hf and det(0,1)==9 and e[2]*e[3]*det(2,3)==15
    return l,hf,Fraction(triple-2*pair,hf)

if __name__=="__main__":
    groups = [singlets(k) for k in (2,4,6)]
    assert list(map(len,groups))==[2,7,2]
    candidates = sum(groups,[])
    for relative in (1,-1):
        survivors = exact_kernel(constraints([normal_rotation(relative)],candidates), len(candidates))
        print("relative frame sign",relative,"dimensions",list(map(len,groups)),"Spin7 kernel",len(survivors))
        assert len(survivors)==1
        for coeff in survivors:
            vec=combine(coeff,candidates)
            assert not operator_on_vector(normal_rotation(relative),vec)
            assert vec.get(15 + (15<<8)) != 0
            print("  nonzero torus degrees",sorted({m.bit_count() for m in vec}),"terms",len(vec),
                  "basis",[(i,str(v)) for i,v in coeff.items()])

    print("Fixture, hafnian, cubic ratio",kinematics())

    ib = [singlets(k,True) for k in (2,4,6)]
    pool = sum(ib, [])
    for sign in (1,-1):
        ker = exact_kernel(constraints([normal_rotation(sign,True)],pool),len(pool))
        assert list(map(len,ib)) == [1,15,1] and len(ker) == 2
        print("IIB", list(map(len,ib)),sign, len(ker))
        for v in ker:
            coeff = combine(v,pool)
            print("  IIB all-left and all-right scalar reads",coeff.get(15+(15<<8),0),coeff.get(240+(240<<8),0))
