"""One-core exact calibration on a Fourier-mode 166 theta. No production data.

Analytic factors 1/i are removed per ordinary edge. Their twelfth power is +1.
Changing the B3 frequency changes its sign in every route independently.
"""
import sys
from pathlib import Path
from fractions import Fraction as F
from math import prod

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from check_normalization import det

DIM = 6
axes = tuple(range(DIM))
edges = [(0, 11)]  # Relative vertices L=0, b1..b5=1..5, c1..c5=6..10. R=11.
for first in (1, 6):
    nodes = [0, *range(first, first+5), 11]
    edges.extend(zip(nodes, nodes[1:]))


def sign(word):
    return (-1)**sum(a > b for i, a in enumerate(word) for b in word[i+1:])


def exact_inverse_covariance(j, mu_mask, gamma_mask, d):
    """Invert Q on one acyclic block and use the field-first odd pairing."""
    upper = tuple(sorted((*mu_mask, j)))
    omega = sign(upper + gamma_mask) * (-1)**len(gamma_mask)
    delta = F((-1)**(1+len(upper)), omega)
    wedge_entry = d * (-1)**sum(a < j for a in mu_mask)
    return delta / wedge_entry


def heat_component(j, mu_mask, gamma_mask, d):
    """Expand the ordered, contracted difference kernel directly at its two ports."""
    monomial = []
    factor = F(-1, d)  # indexed unit; Fourier homotopy scalar after stripping 1/i
    for a in axes:
        if a == j:
            factor *= (-1)**a  # interior product of the ordered six-form
        elif a in mu_mask:
            monomial.append(a)
        else:
            assert a in gamma_mask
            factor *= -1  # difference at the other vertex
            monomial.append(DIM+a)
    # Move the odd indexed mu end across the gamma-end forms.
    return factor * sign(monomial) * (-1)**len(gamma_mask)


def covariances(flip):
    ref, indexed = [], []
    for path in (1, -1):  # directed frequency B is +i and C is -i
        for j in axes:
            tail, head = axes[:j], axes[j+1:]
            mu_at_tail = bool(len(tail) % 2)
            mu, gamma = (tail, head) if mu_at_tail else (head, tail)
            assert len(mu) % 2 == 1 and len(gamma) % 2 == 0
            d = path * (1 if mu_at_tail else -1)
            if flip and path == 1 and j == 2:
                d = -d
            ref.append(exact_inverse_covariance(j, mu, gamma, d))
            indexed.append(heat_component(j, mu, gamma, d))
    assert ref == indexed
    return ref


def gaussian_ratio(cov):
    # Divide out the free determinant. Ring order is B1..B6,C6..C1.
    ring = cov[:6] + list(reversed(cov[6:]))
    def matrix(t):
        n = len(ring)
        m = [[F(int(i == j)) for j in range(n)] for i in range(n)]
        for i, p in enumerate(ring):
            m[i][(i+1) % n] = -t*p
        return m
    # 13 grid points verify all coefficients of the degree-12 determinant.
    for t in range(-6, 7):
        assert det(matrix(t)) == 1-t**12*prod(ring)
    return prod(ring)  # multilinear coefficient of the inverse determinant


def spatial_matrices(flip, suppress_real=False):
    spatial, extended, velocities = [], [], []
    factor = 1
    for e, (left, right) in enumerate(edges):
        j = (e-1) % DIM
        w = (1 if e <= 6 else -1) * (-1 if flip and e == 3 else 1)
        if suppress_real and j == 5:
            w = 0
        velocities.append([int(e != 0 and j == k)*w for k in axes])
        for k in axes:
            rate = velocities[e][k]
            row = [(int(left == v)-int(right == v))*int(k == l)
                   for v in range(11) for l in axes]
            extended.append(row + [-rate*int(e == t) for t in range(1, 13)])
            if e and k == j:
                factor *= (-1)**j*w
            else:
                spatial.append(row)
    # After solving out the cut directions, two cycle rows per component,
    # indexed by B-minus-A and C-minus-A. A is the marked edge.
    joint_rows = [[-velocities[e][k]*int((e-1)//6 == cycle) for e in range(1, 13)]
                  for cycle in range(2) for k in axes]
    split_order = [i for i in range(12) if i % 6 != 5] + [5, 11]
    return factor*det(spatial), det(extended), det(joint_rows), det([joint_rows[i] for i in split_order])


def run(flip):
    p = covariances(flip)
    ref = gaussian_ratio(p)
    fixed, full, joint, split = spatial_matrices(flip)
    assert fixed == full == joint == ref and split == -joint
    assert -ref == (-1 if not flip else 1)
    assert spatial_matrices(flip, suppress_real=True) == (0, 0, 0, 0)
    print("B3 reflected" if flip else "nominal")
    print("B and C component covariances in stripped units", *[tuple(map(int, v)) for v in (p[:6], p[6:])])
    print("cyclic Gaussian", ref, "tree defect", -1, "two-loop defect", -ref)
    print("66D marked", fixed, "78D extended", full, "joint residual", joint, "separated residual", split)


def colored_reference(flip):
    """Start at the kinetic action and ordered vertex polynomials of the 166 coloring."""
    # Each end has a field type, mask, odd coefficient identifier (if any), edge id.
    # Odd coefficients below are residual m, B1 mu f, B1 gamma h, and external eta.
    vertices = [[] for _ in range(12)]
    vertices[0].append(("mu", axes, 0, 0))
    vertices[11].append(("gamma", (), None, 0))
    covariance = []
    for e, (tail_vertex, head_vertex) in enumerate(edges[1:], 1):
        j = (e-1) % DIM
        tail, head = axes[:j], axes[j+1:]
        mu_tail = (len(tail) % 2 == 1) or e == 1
        I, J = (tail, head) if mu_tail else (head, tail)
        v_mu, v_gamma = (tail_vertex, head_vertex) if mu_tail else (head_vertex, tail_vertex)
        odd = (1+len(I)) % 2
        assert odd == len(J) % 2 and odd == int(e == 1)
        vertices[v_mu].append(("mu", I, 1 if odd else None, e))
        vertices[v_gamma].append(("gamma", J, 2 if odd else None, e))
        d_mu = (1 if e <= 6 else -1)*(1 if mu_tail else -1)
        if flip and e == 3:
            d_mu = -d_mu
        # In the plus exponential S0 = [Omega] mu * (d gamma), with
        # opposite incoming frequency at gamma. Put the coefficient fields last.
        free = -d_mu*sign(I+(j,)+J)*(-1)**(odd*(1+len(J)))
        covariance.append(F(1 if odd else -1, free))
    for v in range(1, 11):
        is_external_mu = v == 1
        vertices[v].append(("mu" if is_external_mu else "gamma", (),
                            3 if is_external_mu else None, 13))
    # Expand all local vertices in ordered superfields. BF uses increasing mu
    # edges with the external mu last. The root zero-mode trace supplies Omega_R.
    tokens, species_word, counts = [], [], []
    for v, ports in enumerate(vertices):
        ports = sorted(ports, key=lambda r: (r[0] != "mu", r[3]))
        counts.append(sum(species == "mu" for species, _, _, _ in ports))
        species_word.extend(e for species, _, _, e in ports if species == "mu")
        for _, mask, field, _ in ports:
            tokens.extend(DIM*v+a for a in mask)
            if field is not None:
                tokens.append(72+field)
        if v == 11:
            tokens.extend(DIM*v+a for a in axes)
    assert sorted(tokens) == list(range(76))
    assert counts.count(2) == 7 and counts.count(0) == 5
    kinetic = prod(covariance)
    vertex = sign(tokens)
    sigma = sign(species_word)
    ring = vertex*kinetic
    fixed, full, joint, split = spatial_matrices(flip)
    # Physical indexed Laplacian conversion once on the tree and on every edge.
    assert -ring == (-1)**13*sigma*joint == -sigma*fixed == -sigma*full
    assert -ring != (-1)**13*sigma*split
    print("released coloring, B3 reflected" if flip else "released coloring, nominal")
    print("odd B1 covariance", covariance[0], "kinetic product", kinetic,
          "vertex/source order", vertex, "Wick", sigma, "tree", -1, "loop", -ring)


def ward_endpoints():
    # Active marked port: S0=-ug, Qm=u, Qu*=-g, Delta=-d_m d_g+d_u d_u*.
    # On m*eta*g the short defect is -k0; the Q insertion is u*g*eta.
    # The finite-shell Gaussian covariance <ug>/hbar is k0-k1.
    k0, k1 = F(3, 4), F(1, 4)
    for ring in (1, -1):
        lower = -k0*ring
        flux = (k0-k1)*ring
        upper = -k1*ring
        assert lower + flux == upper and -lower + flux != upper
        print("finite shell, ring", ring, "short", lower, "Q insertion", flux, "upper", upper)


def chart_check():
    # A fixed. Coordinates are T_B,T_C, followed by five cumulative fractions on B and C.
    chart = []
    for path in range(2):
        for j in axes:
            totals = [F(int(path == q), 6) for q in range(2)]
            fractions = [6*int(path == q)*(int(j == a)-int(j == a+1))
                         for q in range(2) for a in range(5)]
            chart.append(totals+fractions)
    at_unit_times = det(chart)
    assert at_unit_times == -6**10
    print("166 path chart at unit edge times", at_unit_times, "orientation", -1)


def classical_row():
    # Read the unprojected classical source, never an S3 measurement.
    import json
    stages = HERE.parent / "strategy/agent-B/stages"
    packet = HERE.parent / "audit-twisted/replay/d9/d9-mixed-result.json"
    row = next(r for r in json.loads((stages / "rows_000.json").read_text()) if r["row"] == 9)
    exact = F(json.loads(packet.read_text())["physical_rows"][9])
    p = 2147483629
    def balanced(x):
        return (x + p//2) % p - p//2
    terms = [tuple(map(balanced, row[name])) for name in ("term_c5c7", "term_c7c5")]
    assert terms == [(-25256, 25256)]*2 and exact == 12628
    unsigned = sum(F(second-first, 8) for first, second in terms)
    assert unsigned == exact and -unsigned == -12628
    print("stored row 9 classical blocks", terms, "D9 rational", exact, "unit left read", -unsigned)


if __name__ == "__main__":
    run(False)
    run(True)
    colored_reference(False)
    colored_reference(True)
    ward_endpoints()
    chart_check()
    classical_row()
    print("All calibration checks passed.")
