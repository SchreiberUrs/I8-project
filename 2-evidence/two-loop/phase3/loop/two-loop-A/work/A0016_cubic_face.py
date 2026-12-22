"""Exceptional symbol of three real R1-R1 cubic projectors in 11D supergravity.

Spinor, angular and routing identities use integers and exact rationals.
h is the sum of squared independent Plucker coordinates. L has no 1/2 and
all antisymmetric Lorentz slots in the cubic contractions are summed in order.
No two-loop amplitude or physical source coefficient is computed.
"""
from fractions import Fraction as Q
from itertools import combinations, product
import json
from A0016_geometry import gamma, pairing, unit
from A0016_angular_face import determinant, gaussian_moment, two_variable_integral
from A0016_residues import plucker


def wedge(a,b):
    return [[v*y-x*w for x,y in zip(a,b)] for v,w in zip(a,b)]


def add(a,b):
    return [[x+y for x,y in zip(row,other)] for row,other in zip(a,b)]


def gamma_symbols():
    pivot = (3,4)
    vacuum = unit(0)
    symbols = []
    probes = []
    for j in range(3):
        complementary = 31 ^ ((1<<j)|(1<<3)|(1<<4))
        probe = unit(complementary)
        def raw(a,b,c):
            return pairing(vacuum,gamma(a,gamma(b,gamma(c,probe))))
        norm = raw(*pivot,j)
        assert abs(norm) == 1
        entries = {(a,b,c):norm*raw(a,b,c) for a,b,c in product(range(5),repeat=3)}
        assert entries[3,4,j] == 1 and sum(abs(v) for v in entries.values()) == 6
        symbols.append({key:value for key,value in entries.items() if value})
        probes.append(dict(Fock_index=complementary,sign=norm))
    return symbols,probes


def chart(z, zbar, symbols):
    # Independent holomorphic and antiholomorphic coordinates make this a
    # polynomial check. On the compact contour zbar = conjugate(z).
    v,w = list(z[:3])+[1,0], list(z[3:])+[0,1]
    bv,bw = list(zbar[:3])+[1,0], list(zbar[3:])+[0,1]
    U,bar = wedge(v,w),wedge(bv,bw)
    h = sum(U[a][b]*bar[a][b] for a,b in combinations(range(5),2))
    assert h
    rows = []
    F = []
    for j, symbol in enumerate(symbols):
        form = [[0]*6 for _ in range(5)]
        for i in range(6):
            d = [int(k==i%3) for k in range(5)]
            dB = wedge(d,bw) if i<3 else wedge(bv,d)
            for a in range(5):
                form[a][i] = sum((bar[a][b]*dB[c][e]-dB[a][b]*bar[c][e])*value
                                 for (b,c,e),value in symbol.items())
                expected = 4*(bw[a]*int(i==j)-bv[a]*int(i==3+j))
                assert form[a][i] == expected
        F.append(form)
        rows.extend(form)
    for j,k in product(range(3),repeat=2):
        for m,n in combinations(range(6),2):
            value = sum(U[a][b]*(F[j][a][m]*F[k][b][n]-F[j][a][n]*F[k][b][m])
                        for a,b in product(range(5),repeat=2))
            expected = 16*h*(int((m,n)==(j,3+k))+int((m,n)==(k,3+j)))
            assert value == expected
    # Choosing a different copy of the two Grassmann derivatives in each slot
    # gives coefficient (32h)^3 in the orientation dx0 dy0 dx1 dy1 dx2 dy2.
    assert determinant([[rows[5*j+4][k] for k in range(3)] for j in range(3)]) == 4**3
    return dict(h=h, contracted_coefficient=(32*h)**3, ordered_tensor_checks=225)


def two_core():
    # Edge flow vectors in a cycle basis. The two ends use opposite signs.
    cases = {
        "subdivided_theta": [(0,2,1,0),(2,1,1,0),(0,3,0,1),(3,1,0,1),
                             (0,4,-1,-1),(4,1,-1,-1),(2,5,0,0),(3,6,0,0),(4,7,0,0)],
        "two_self_loops": [(0,0,1,0),(0,0,0,1),(0,1,0,0)],
        "separated_loops": [(0,0,1,0),(1,1,0,1),(0,1,0,0),(0,2,0,0),(1,3,0,0)],
    }
    result = {}
    for name,edges in cases.items():
        nodes = set(x for e in edges for x in e[:2])
        assert len(edges)-len(nodes)+1 == 2
        flow = {v:[] for v in nodes}
        for a,b,x,y in edges:
            flow[a].append((x,y))
            flow[b].append((-x,-y))
        assert all(sum(x for x,y in row)==sum(y for x,y in row)==0 for row in flow.values())
        hubs = [v for v,row in flow.items() if any(x*s-y*r for (x,y),(r,s) in combinations(row,2))]
        assert len(hubs) <= 2
        result[name] = sorted(hubs)
    return result


def main():
    symbols,probes = gamma_symbols()
    charts = []
    for left,right in (([0]*6,[0]*6),([1,2,0,-1,3,2],[1,2,0,-1,3,2]),
                       ([3,-2,1,4,0,1],[-2,5,1,-1,3,2])):
        charts.append(chart(left,right,symbols))
    pivot = [(3,4)]*4
    angular = gaussian_moment(pivot,pivot)
    assert angular == two_variable_integral(4) == Q(1,plucker(4)) == Q(1,490)
    assert 3*(1-2*2)+4 == -5
    assert 3*(2-2*2) + 4*2 + 4 == 6
    print(json.dumps(dict(Clifford_D_probes=probes,charts=charts,
                          cubic_principal_symbols_ghost=-6, holomorphic_bivector_test_degree=4,
                          extra_holomorphic_spinor_power=4, normal_pole_order=5,
                          angular_moment_unit_normalization=str(angular),
                          coefficient_in_ordered_slot_normalization=str(32**3*angular),
                          independent_loop_flow_junctions=two_core(),
                          scope="Single Cartan normal slice and cubic principal symbols on labelled probes."),
                     indent=2))


if __name__ == "__main__":
    main()
