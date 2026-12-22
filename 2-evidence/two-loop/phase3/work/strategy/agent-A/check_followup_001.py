"""Follow-up 001. Integer/rational checks on a specialized rank-three normal fibre.

This script computes group characters on the B9 abstract symbol. It does not
identify an ordinary BV boundary, a physical species quotient, or a global
longitudinal section.
"""
from fractions import Fraction as Q
from itertools import product
from math import prod
from time import process_time


def rank(rows):
    rows = [[Q(x) for x in row] for row in rows]
    pivot = 0
    for col in range(len(rows[0])):
        found = next((i for i in range(pivot, len(rows)) if rows[i][col]), None)
        if found is None:
            continue
        rows[pivot], rows[found] = rows[found], rows[pivot]
        scale = rows[pivot][col]
        rows[pivot] = [v / scale for v in rows[pivot]]
        for i in range(pivot + 1, len(rows)):
            scale = rows[i][col]
            if scale:
                rows[i] = [v-scale*w for v,w in zip(rows[i],rows[pivot])]
        pivot += 1
    return pivot


def addpoly(a,b):
    values = [0] * (len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            values[i+j] += x*y
    return values


# det(1+t g) for the standard representation of S3, its trace, its square
# trace, the size of the conjugacy class, and its sign.
classes = [
    ([1,2,1], 2,2,1,1),
    ([1,0,-1], 0,2,3,-1),
    ([1,-1,1], -1,-1,2,1),
]


def traces(labels):
    data = [classes[i] for i in labels]
    char_f = sum(v[1] for v in data)
    char_f_squared = sum(v[2] for v in data)
    char_sym2 = (char_f**2+char_f_squared)//2
    ext_y = [1,1]  # Y = one trivial line plus the three standard reps.
    for v in data:
        ext_y = addpoly(ext_y,v[0])
    def weight(k):
        return sum(ext_y[i]*ext_y[i-k] for i in range(k,len(ext_y)))
    char_spin2 = weight(2)-weight(4)
    return char_sym2, char_spin2


def label_geometry():
    axes = [tuple(int(i==j) for i in range(3)) for j in range(3)]
    h = [p for p in axes for _ in range(3)] + [(-3,-3,-3)]
    assert all(sum(p[i] for p in h)==0 for i in range(3)) and rank(h)==3
    assert 10-1-rank(h)==6
    # V = kernel of ten individual annihilator equations and one vector sum,
    # modulo the three common skew tilts. Check the defining linear ranks.
    rows = []
    for i,p in enumerate(h):
        line = [0]*30
        line[3*i:3*i+3] = p
        rows.append(line)
    for axis in range(3):
        rows.append([int(k%3==axis) for k in range(30)])
    tilts = []
    for i,j in [(0,1),(0,2),(1,2)]:
        v = [[0]*3 for _ in h]
        for a,p in enumerate(h):
            v[a][j],v[a][i] = p[i],-p[j]
        flat = sum(v, [])
        assert all(sum(x*y for x,y in zip(eq,flat))==0 for eq in rows)
        tilts.append(flat)
    assert rank(rows)==13 and rank(tilts)==3 and 30-13-3==14


def run():
    label_geometry()
    assert traces((0,0,0))==(21,1638)
    sums = [0,0]
    for labels in product((0,2),repeat=3):
        size = prod(classes[i][3] for i in labels)
        sy,spin = traces(labels)
        sums[0] += size*sy
        sums[1] += size*sy*spin
    assert sums[0] == 27*3 and sums[1]%27==0
    print("Conserving nonsoft rank-three point. dim F = 6; dim V = 14.")
    print("Labelled abstract fibre =",21*1638)
    print("C3^3 invariant dimensions, flavour and full abstract fibre =",sums[0]//27,sums[1]//27)
    for signs in [(0,0,0),(1,0,0),(1,1,0),(1,1,1)]:
        trace_sum = 0
        for labels in product(range(3),repeat=3):
            sy,spin = traces(labels)
            scale = prod(classes[j][3]*classes[j][4]**s for j,s in zip(labels,signs))
            trace_sum += scale*sy*spin
        assert trace_sum%216==0
        print("S3^3 multiplicity for sign exponents",signs,"=",trace_sum//216)
    # One spinor ghost with an even number of gravitini is odd under central -1.
    assert all((-1)**(1+n)==-1 for n in range(0,11,2))
    print("Central Spin sign excludes 10 bosonic waves; 9C+1psi passes this necessary test.")


if __name__ == "__main__":
    start=process_time()
    run()
    print(f"CPU seconds {process_time()-start:.3f}")