"""Offline, exact replay of the genus-one contact measurement. Run with python -B."""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, product
import json
from math import factorial, prod
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent


def verify_inputs():
    pins = json.loads((ROOT / "followup/inputs.json").read_text(encoding="utf-8-sig"))
    for name, meta in pins.items():
        data = (ROOT / name).read_bytes()
        if len(data) != meta["bytes"] or sha256(data).hexdigest() != meta["sha256"]:
            raise ValueError("Input mismatch: "+name)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def solve(matrix, rhs):
    size = len(matrix)
    assert all(len(row) == size for row in matrix)
    a = [list(map(Q,row))+[Q(v)] for row,v in zip(matrix,rhs,strict=True)]
    for i in range(size):
        j = next(k for k in range(i,size) if a[k][i])
        a[i],a[j] = a[j],a[i]
        a[i] = [x/a[i][i] for x in a[i]]
        for k in range(size):
            if k != i and a[k][i]:
                a[k] = [x-a[k][i]*y for x,y in zip(a[k],a[i])]
    solution = [row[-1] for row in a]
    assert [dot(row,solution) for row in matrix] == list(rhs)
    return solution


def ward_rows():
    from normal_forms import (combo,geom_vars,hol,inner,make_basis,omega,power,shift,star,wedge)
    basis = make_basis()
    grav,ns,axion = geom_vars("IIB")
    j2 = power(omega(grav),2)
    def row(form):
        return [inner(x,form) for x in basis]
    def four(ids):
        return hol([grav[i] for i in ids])
    def difference(a,b):
        return combo([(1,omega([grav[a]])),(-1,omega([grav[b]]))])
    def primitive(a,b,c,d):
        return row(wedge(j2,wedge(difference(a,b),difference(c,d))))
    # Real unit Z scalar, expanding (l1+i r1)...(l4+i r4)/4.
    terms = []
    for choice in product((0,1),repeat=4):
        degree = sum(choice)
        if degree % 2 == 0:
            order = [i+4*k for i,k in enumerate(choice)]
            parity = sum(a>b for a,b in combinations(order,2))
            terms.append((Q((-1)**(parity+degree//2),4),four(sorted(order))))
    mixed = hol([(a,b,e if i in (0,1) else -e) for i,(a,b,e) in enumerate(grav) if i in (0,1,4,5)])
    source = [row(hol(grav)),row(wedge(j2,four(range(4)))),row(wedge(j2,combo(terms))),
              primitive(0,1,2,4),primitive(0,4,1,5),row(wedge(j2,mixed))]
    # Explicit real external-tensor tests on opposite chiral factors.
    anti = combo([(1,{15:1}),(-1,star({15:1},8))])
    bivector = difference(0,1)
    test35 = [Q(v,inner(anti,anti)) for v in row(wedge(anti,shift(anti,8)))]
    test21 = [Q(v,inner(bivector,bivector)) for v in row(wedge(bivector,shift(star(bivector,8),8)))]
    assert test21 == [0,1,-1,0,0,0,0] and test35 == [0,0,0,1,-1,0,0]
    internal = hol([(a,b,-w if i in (0,1,6,7) else w) for i,(a,b,w) in enumerate(grav)])
    return source, row(hol(axion)), row(hol(ns)), test35, test21, row(internal)


def torus_graphs():
    # Cubic Taylor coefficient of the four-insertion scalar torus correlator.
    # Use s+t+u=0. Every degree-one vertex integrates to zero.
    coeff = []
    edges = list(combinations(range(4),2))
    for s,t in ((2,3),(-4,7),(5,8)):
        u = -s-t
        weights = dict(zip(edges,(s,t,u,u,t,s)))
        graph = Counter()
        for terms in combinations_with_replacement(edges,3):
            degree = Counter(k for edge in terms for k in edge)
            if 1 in degree.values():
                continue
            symmetry = prod(factorial(x) for x in Counter(terms).values())
            graph[len(degree)] += Q(prod(weights[e] for e in terms),symmetry*s*t*u)
        assert set(graph) == {2,3}
        coeff.append([graph[2],graph[3]])
    assert all(x == coeff[0] for x in coeff)
    return coeff[0]


def measure():
    from followup.local_ward import local_spectrum,primitive_trace
    spectra = [local_spectrum(n) for n in (5,6)]
    assert spectra == [{"0001000":1},{"0200000":1,"0000020":1,"0002000":2,"0100010":1}]
    traced720 = primitive_trace(((3,0),(0,3),(3,9),(-1,-8),(-4,-5),(-1,1)))
    from followup.sphere_calibration import sphere_data
    from followup.stabilizers import stabilizer_check
    from followup.torus_component import measure_internal_scalars
    (a,b), samples = sphere_data()
    mhv = b+Q(5,32)*a
    source,z,s,read35,read21,xx = ward_rows()
    # Sphere: the product of two independent Spin(7) singlets leaves columns 0 and 5.
    sphere_coordinates = solve([[r[0],r[5]] for r in (source[0],source[4])],[mhv,0])
    sphere = [sphere_coordinates[0],0,0,0,0,sphere_coordinates[1],0]
    assert all(dot(r,sphere) == 0 for r in source[3:])
    s_cal, z_cal = [dot(row,sphere) for row in source[1:3]]
    matrix = source+[read35]
    certificate = solve(list(zip(*matrix)),z)
    # For a unit change of b_Z leave all lower-point data fixed.
    shift = solve(source+[z],[0]*6+[1])
    response = dot(read35,shift)
    assert response != 0
    fixed = stabilizer_check()
    assert fixed == [[15,0,0],[10,1,0]]
    xx_polynomial,xx_samples = measure_internal_scalars()
    d_xx = xx_polynomial[1]+Q(5,32)*xx_polynomial[0]
    by_genus = {}
    for g in range(3):
        x = 3-2*g
        descendant = Q(x*(x+1),3)
        lower = [mhv,s_cal*Q(6-g,6),z_cal*Q(x,3),0,0,0]
        tau = solve(matrix,lower+[0])
        if g <= 1:
            assert solve(source+[read21],lower+[0]) == tau
        d_z = dot(z,tau)
        b_z = d_z-Q(5,32)*descendant
        at_b_zero = solve(source+[z],lower+[Q(5,32)*descendant])
        assert dot(read35,at_b_zero) + b_z*response == 0
        if g == 1:
            independent = solve(source+[xx],lower+[d_xx])
            direct_b = dot(z,independent)-Q(5,32)*descendant
            assert independent == tau and direct_b == b_z
            xx_at_zero = dot(xx,at_b_zero)
        if g == 0:
            assert tau == sphere and b_z == 0
        by_genus[g] = dict(a=descendant,b=b_z,D=d_z,m35_at_zero=dot(read35,at_b_zero),
                           coordinates=tau)
    # The DGPR torus measure has volume 2*pi/3, with overall pi for R^4.
    # c1 divided by zeta(2)zeta(3); pi^2/zeta(2)=6. Only D3 has a zeta(3) term.
    d3, triangle = torus_graphs()
    c1 = Q(2,3)*6*d3/4**6
    # Genus-two separating divisor: flux pi, orbifold 1/4, both volumes 2*pi/3.
    integral_over_pi3 = Q(2,5)*Q(1,4)*Q(2,3)**2
    c2 = 3*integral_over_pi3*36/4**6  # c2 / zeta(2)^2
    # Green-Wen lowering: units zeta(3)^2, zeta(2)zeta(3), zeta(2)^2, zeta(6).
    x_values = [3,1,-1,-3]
    e1 = [2,Q(4,3),Q(-8,5),Q(-4,9)]
    product01 = [4,Q(16,3),Q(-16,3),0]
    raw = [(a-Q(b,2))/Q(x-2,2) for x,a,b in zip(x_values,e1,product01)]
    d = [v/raw[1] for v in raw]
    N = c1*by_genus[1]["b"]/d[1]
    independent_N = c2*by_genus[2]["b"]/d[2]
    assert independent_N == N
    return {"local_SU8_spectra":spectra,"trace_720_before_common_trace_factor":traced720,
            "torus_XX_polynomial":xx_polynomial,"torus_XX_samples":xx_samples,
            "XX_row":xx,"D_XX":d_xx,"D_XX_at_b_zero":xx_at_zero,"XX_response":dot(xx,shift),
            "b_Z_from_nonzero_torus_integral":direct_b,"sphere_MHV_polynomial":[a,b], "sphere_samples":samples, "source_and_35_rows":matrix,
            "Z_row":z,"S_row":s,"dual_certificate":certificate,
            "fixed_dimensions_algebra_21_35":fixed,"m35_response_to_unit_b":response,
            "genus":by_genus,"torus_graph_weights":[d3,triangle],
            "quartics_in_zeta_units":[c1,c2],"modular_modes_in_zeta_units":d,
            "pure_ZZ_normalization":N,"genus_two_normalization":independent_N,
            "NS_projection":dot(s,shift),"NS_normalization":N*dot(s,shift)}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    verify_inputs()
    output = json.dumps(measure(),default=str,sort_keys=True,indent=2)
    if sys.argv[1:] == ["--verify-receipt"]:
        saved = json.loads((ROOT/"followup/result.json").read_text(encoding="utf-8-sig"))
        if json.loads(output) != saved:
            raise SystemExit("Recorded result differs from recomputation.")
    elif sys.argv[1:]:
        raise SystemExit("Usage: python -B replay_followup.py [--verify-receipt]")
    print(output)
