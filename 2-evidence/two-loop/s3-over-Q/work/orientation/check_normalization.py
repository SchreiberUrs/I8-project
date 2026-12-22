"""Exact, one-core checks of the trace conversion. No S3 numerical outputs are read."""
import json
import math
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
INPUT = HERE.parent / "twisted/shared/theta-tests"


def det(a):
    """Fraction-free determinant after individually clearing row denominators."""
    a = [list(map(F, row)) for row in a]
    ds = [math.lcm(*(x.denominator for x in row)) for row in a]
    m = [[int(d*x) for x in row] for row, d in zip(a, ds)]
    n, sg, prev = len(m), 1, 1
    for j in range(n-1):
        k = next((i for i in range(j, n) if m[i][j]), None)
        if k is None:
            return F(0)
        if j != k:
            m[j], m[k] = m[k], m[j]
            sg = -sg
        p = m[j][j]
        for i in range(j+1, n):
            b = m[i][j]
            for k in range(j+1, n):
                m[i][k] = (m[i][k]*p - b*m[j][k])//prev
        prev = p
    return F(sg*m[-1][-1], math.prod(ds))


def inverse(a):
    n = len(a)
    m = [list(map(F, row)) + [F(i == j) for j in range(n)] for i, row in enumerate(a)]
    for j in range(n):
        k = next(i for i in range(j, n) if m[i][j])
        m[j], m[k] = m[k], m[j]
        p = m[j][j]
        m[j] = [x/p for x in m[j]]
        for i in range(n):
            if i != j and m[i][j]:
                b = m[i][j]
                m[i] = [x-b*y for x, y in zip(m[i], m[j])]
    return [r[n:] for r in m]


def covariance_samples(inv):
    # Real Gaussian density exp(-x^T G x). Reconstruct its second moment exactly.
    m = [[v/2 for v in r] for r in inv]
    for j in range(len(m)):
        w = m[j][j]
        x = [r[j]/w for r in m]
        yield w, x
        m = [[v-w*x[i]*x[k] for k, v in enumerate(row)] for i, row in enumerate(m)]
    assert not any(any(r) for r in m)


def graph_check(case):
    shape = case["shape_edges_per_path"]
    a, b, c = shape
    U = a*b+b*c+c*a
    n, ecount, dim = 11, 13, 6
    ids, edges, slots, sid = [], [], [], 1
    # Root at R. B is edge by non-root vertex, tail + and head -.
    for r, length in enumerate(shape):
        interior = list(range(sid, sid+length-1))
        sid += len(interior)
        path = [0]+interior+[n]
        ids.extend([r]*(length-1))
        for j in range(length):
            edges.append([int(i == path[j])-int(i == path[j+1]) for i in range(n)])
            slots.append((r,j))
    gram = [[sum(row[i]*row[j] for row in edges) for j in range(n)] for i in range(n)]
    assert det(gram) == U
    gi = inverse(gram)
    ks = [case["legs"][q["external_leg"]]["momentum"] for q in case["interior_vertices_in_path_order"]]
    k = [[0]*5]+ks
    centers = [[sum(gi[i][j]*k[j][d] for j in range(n)) for d in range(5)] for i in range(n)]
    current = [[sum(row[i]*centers[i][d] for i in range(n)) for d in range(5)] for row in edges]
    # Tangents in the order totals A,B at fixed C, then cumulative fractions on the 3 paths.
    dt = []
    for r, j in slots:
        dt.append([F(int(r == col),shape[r]) for col in (0,1)] +
                  [shape[r]*int(r == s)*(int(j == f)-int(j == f+1))
                   for s in range(3) for f in range(shape[s]-1)])
    z = [(1,0),(0,1),(-1,-1)]
    v = [(-2,1),(1,-2),(1,1)]
    def momentum_det(frame):
        return det([[coef*h for coef in frame[r] for h in leg] for r,leg in zip(ids,ks)])
    dz, db = momentum_det(z), momentum_det(v)
    assert dz and db == 243*dz
    # Row order on each heat kernel: du1,...,du5,dw.
    # Column order: at each of the 11 vertices (bar z1,...,bar z5,s), then the 12 tangents.
    def direct(x):
        m = []
        for e, row in enumerate(edges):
            real = sum(v*y for v,y in zip(row,x))
            for d in range(dim):
                rate = -current[e][d] if d < 5 else -real/2
                m.append([row[j]*int(d == g) for j in range(n) for g in range(dim)]
                         + [rate*dy for dy in dt[e]])
        assert len(m) == len(m[0]) == dim*ecount
        return det(m)
    def marked(x, mark):
        # At t=1, the positive unmarked propagator is the contraction of the
        # edge volume by (u1,...,u5,w/2). Evaluate all forms on vertex space.
        rows, factor = [], F(1)
        for e, row in enumerate(edges):
            spatial = [[v*int(d == g) for v in row for g in range(dim)] for d in range(dim)]
            if e == mark:
                rows.extend(spatial)
                continue
            vec = current[e] + [sum(v*y for v,y in zip(row,x))/2]
            p = next((i for i,v in enumerate(vec) if v), None)
            if p is None:
                return F(0)
            factor *= (-1)**p * vec[p]
            rows.extend([[a-vec[d]/vec[p]*b for a,b in zip(spatial[d],spatial[p])]
                         for d in range(dim) if d != p])
        assert len(rows) == len(rows[0]) == 66
        return factor*det(rows)

    # pi sqrt(U) times the real pushforward and U^5 times the complex cut Gaussian.
    direct_weight = sum(w*direct(x) for w,x in covariance_samples(gi))
    primitive_factored = F(c,8*U)*math.prod(t**(t-1) for t in shape)*dz
    # Translation in the common radial direction changes each u,w by a
    # spatial tangent. Thus the 12-form descends to the time quotient.
    chart = det([[1]+dy for dy in dt])
    assert (chart > 0) == ((shape[1]-1)%2 == 0)
    if case["name"] == "case-166":
        for mark in (0, 1, 12):
            face = sum(w*marked(x,mark) for w,x in covariance_samples(gi))
            assert face*chart*(-1)**mark == direct_weight
            print("66D marked control",mark+1,face,"chart",chart,"oriented match",True,flush=True)
    print(case["name"], "Dprimitive", dz, "Dpackage", db, "joint", direct_weight,
          "split", primitive_factored, "ratio", direct_weight/primitive_factored, flush=True)
    return direct_weight/primitive_factored


def order_sign(permutation):
    return (-1)**sum(a>b for i,a in enumerate(permutation) for b in permutation[i+1:])


def controls():
    # Residual cycle order A(1..5,r), B(1..5,r). Target has A(1..5),B(1..5),rA,rB.
    assert order_sign(list(range(5))+list(range(6,11))+[5,11]) == -1
    # Propagator and marked BV shuffle: first heat edge, 12 positive time propagators.
    assert (-1)**12 == (-1)**math.comb(12,2) == (-1)**math.comb(13,2) == 1
    # All placements of the marked kernel. This counts previous odd species
    # derivatives crossing each analytic kernel in (kernel * derivative)^13.
    for mark in range(13):
        odd_crossings = sum(j for j in range(13) if j != mark)
        assert (-1)**odd_crossings == (-1)**mark
    # Complementary sign between a single tree and a two-loop joint block is detected above.
    for d in (1,5):
        # Scaling the d Schwinger times by epsilon and translating by one
        # gives a denominator (d+1+sum v)^(d+1); integrate consecutively.
        wheel = F(1)
        for power in range(d+1,1,-1):
            wheel /= power-1
        wheel /= d+1
        assert wheel == F(1,math.factorial(d+1))
    for L, eps in ((3,1),(7,2),(11,1)):
        actual = 1/(1+F(eps,L))-F(1,2)
        assert actual == F(1,2)-1/(1+F(L,eps))
    assert F(1,2)-F(1,4)==F(1,4)
    # Unit action: common physical scale hbar_phys^2 kappa_11^4 / pi^10 removed.
    kap_alpha = F(4,2**10*384**3)
    assert kap_alpha == F(1,2**29*27)
    stripped = (F(1,2),-F(1,8),-F(1,8),F(1,2))   # W,G(classical),U,K5/alpha; Gate units
    v = -F(1,64)
    w0, g0, u0, k0 = stripped
    w, g, u, k = [v*y for y in stripped]
    # Here w denotes the kinetic coefficient, so the edge is its reciprocal.
    C = k**3*u**4/g**5/w*kap_alpha
    L = 4*(-g)**7*u**5/w**13 * -F(1,2**10*243)
    assert C/v == -F(1,2**28*27) and L/v == F(1,2**19*243)
    unitP = g0**4*u0**4/w0**7
    assert (C/v/unitP,L/v/unitP) == (-F(1,55296),F(1,972))
    assert -C/L == F(9,512) and -C/(-L) == -F(9,512)
    print("Split convention:", "classical",C/v/unitP,"loop",L/v/unitP,"target",-C/L, flush=True)


if __name__ == "__main__":
    assert not (HERE/"inbox/STOP").exists()
    controls()
    results = []
    for f in ("inputs.json","inputs-2.json"):
        for case in json.loads((INPUT/f).read_bytes())["cases"]:
            if (HERE/"inbox/STOP").exists():
                raise SystemExit("STOP")
            results.append(graph_check(case))
    assert results == [-1]*5
    print("Distinct joint/split ratios:", sorted(set(results)))
