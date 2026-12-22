"""Rebuild the signed seven-wave observations and the released tree contraction.

Only pinned inputs are read. No detector code, graph-generation code, or
interpolation function from A, B, or the memo is imported.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from math import prod
from pathlib import Path
from zipfile import ZipFile
import gzip
import json
import struct

AUDIT = Path(__file__).resolve().parent
WORKSPACE = AUDIT.parents[1]
RELEASE = WORKSPACE.parent / "I8"
A, B = [WORKSPACE / "loop" / ("two-loop-" + s) / "work" for s in "AB"]
P = 65537


def read(path):
    return json.loads(path.read_bytes())


def verify_input_hashes(mapping):
    for name, want in mapping.items():
        candidates = [d / name for d in (A, B) if (d / name).is_file()]
        assert candidates and any(sha256(x.read_bytes()).hexdigest() == want for x in candidates), name


def mod(x):
    x = Q(x)
    return x.numerator * pow(x.denominator, -1, P) % P


def eliminate(matrix, width=None):
    a = [list(map(Q, row)) for row in matrix]
    if width is None:
        width = len(a[0])
    pivot_row, pivots, det = 0, [], Q(1)
    for j in range(width):
        ix = next((i for i in range(pivot_row, len(a)) if a[i][j]), None)
        if ix is None:
            continue
        if ix != pivot_row:
            a[ix], a[pivot_row] = a[pivot_row], a[ix]
            det = -det
        v = a[pivot_row][j]
        det *= v
        a[pivot_row] = [x/v for x in a[pivot_row]]
        for i in range(len(a)):
            if i != pivot_row and a[i][j]:
                t = a[i][j]
                a[i] = [x-t*y for x,y in zip(a[i], a[pivot_row], strict=True)]
        pivots.append(j)
        pivot_row += 1
    return a, pivots, (det if len(pivots) == width else 0)


def degree_weights(xs, d):
    """Vandermonde-free coefficient of x^d in each Lagrange polynomial."""
    ans = []
    for t in xs:
        others = [x for x in xs if x != t]
        j = len(others) - d
        num = (-1)**j * sum(prod(subset) for subset in combinations(others, j))
        ans.append(Q(num, prod(t-x for x in others)))
    return ans


def angular(grouped, degree, parity_reduced):
    xs = sorted(grouped)
    parity = degree % 2 if parity_reduced else 0
    nodes = [x*x if parity_reduced else x for x in xs]
    k = (degree-parity)//2 if parity_reduced else degree
    weights = degree_weights(nodes, k)
    return [sum(w*Q(y, x if parity else 1) for x,w,y in zip(xs,weights,col,strict=True))
            for col in zip(*(grouped[x] for x in xs), strict=True)]


def flag_vector(rays):
    d, unused, a, b = [(-y,x,y-x) for x,y in rays]
    def pair(*vectors):
        return sum(prod(term) for term in zip(*vectors, strict=True))
    return [pair(a,d)*pair(b,b)*pair(d,d), pair(a,b)*pair(b,d)*pair(d,d),
            pair(a,d)*pair(b,d)**2, pair(a,b,b)*pair(d,d,d)]


def ordinary(z):
    assert len(z["values"]) == 60
    result = [Q(0)]*10
    for mark, degree in enumerate((4,1,2,3),3):
        table = defaultdict(lambda: [Q(0)]*10)
        for key, row in z["values"].items():
            j, t, i = map(int, key.split("-"))
            if j != mark:
                continue
            assert j != i and len(row["contact"]) == 9
            vector = [*map(Q,row["contact"]),sum(Q(x) for sub in row["inner"] for x in sub)]
            table[t] = [a+b for a,b in zip(table[t], vector, strict=True)]
        r = angular(table, degree, True)
        assert r == list(map(Q,z["summary"][str(mark)]))
        result = [a+b for a,b in zip(result, r, strict=True)]
    wall = 4284 * flag_vector(z["flag"])[-1]
    return [*result[1:9], result[0]+result[9]+wall]


def minimal_b(group):
    roots = read(B/f"B6-{group}-rational-dual-0.json")["values"]
    poles = read(B/f"B6-{group}-Q-poles-0.json")["values"]
    reference = read(B/f"B6-{group}-rational-reads-0.json")
    norm = reference["normalization"]
    if group == "3111":
        peer = read(B/"B6-3111-rational-dual-peer-0.json")["values"]
        assert all(roots[k]["v"] == peer[k]["v"] for k in roots.keys() & peer.keys())
        roots.update(peer)
        assert len(roots) == 48 and len(read(B/"B6-3111-wall.json")["excluded"]) == 35
        degrees, wall = (3,1,3,3), (0,0)
    else:
        assert len(roots) == 54
        shifts = read(B/"B6-3321-wall-correction.json")["flags"][0]
        assert norm == shifts["C"]
        degrees = (3,1,1,2)
        wall = [Q(sum(map(Q,v)),norm) for v in zip(*shifts["by_hard"],strict=True)]
    assert roots.keys() == poles.keys()
    result = []
    for output in range(2):
        row = [Q(0)]*10
        for mark, degree in enumerate(degrees,3):
            table = defaultdict(lambda: [Q(0)]*10)
            for key, record in roots.items():
                j, t, spectator = map(int,key.split("/"))
                if j != mark:
                    continue
                assert j != spectator
                contact = [sum(map(Q,v)) for v in zip(*record["v"][output],strict=True)]
                pole = sum(map(Q,poles[key]["values"][output]))
                table[t] = [a+b for a,b in zip(table[t],contact+[pole],strict=True)]
            projected = angular(table,degree,True)
            row = [a+b/norm for a,b in zip(row,projected,strict=True)]
        result.append(row[:8] + [row[8]+row[9]+wall[output]])
    return result


def minimal():
    archive = read(A/"A0011-nine.json")
    verify_input_hashes(archive["sha256"])
    source = [read(A/f"A0011-3210-ordinary-{i}.json") for i in (4,0,1)]
    coords = [flag_vector(s["flag"]) for s in source] + [flag_vector(((1,3),(1,4),(5,-3),(1,3)))]
    values = [ordinary(s) for s in source]
    collision = list(map(Q,read(A/"A0010-collision-sum.json")["functional"]))
    values.append([-3920*x for x in collision[1:]+collision[:1]])
    solved, pivots, det = eliminate([a+b for a,b in zip(coords,values,strict=True)],4)
    assert pivots == [0,1,2,3] and det == -2796970176000
    stop = read(A/"A0010-Q3330.json")
    lower = [*map(Q,stop["homogeneous"]), sum(Q(stop[k]) for k in (
        "regular_polynomial","ordered_inner_exchange","oriented_outer_wall"))]
    rows = [lower] + [row[4:] for row in solved] + minimal_b("3111") + minimal_b("3321")
    assert rows == [list(map(Q,r)) for r in archive["exact_matrix"]]
    fill = [Q(k,504) for k in (0,12,2,8,0,-5,0,-8)]
    assert eliminate(rows)[1] == eliminate([r[:8] for r in rows])[1] == [1,2,3,4]
    assert all(sum(v*x for v,x in zip(fill,r[:8],strict=True)) == r[-1] for r in rows)
    assert all(row[0] == 0 for row in rows)
    return rows, fill


def higher(old, fill):
    new = read(A/"A0011-ten.json")
    verify_input_hashes(new["sha256"])
    row = list(map(Q,read(A/"A0011-low-mhv.json")["low_first_velocity_MHV"])) + [Q(0)]*8
    for mark in (4,5,6):
        raw = read(A/f"A0011-higher-3321-k1-B0-mark{mark}.json")
        verify_input_hashes(raw["inputs"])
        assert len(raw["values"]) == 30
        data = defaultdict(lambda:[Q(0)]*10)
        labels = defaultdict(set)
        for key,v in raw["values"].items():
            t,spec = map(int,key.split("/"))
            labels[t].add(spec)
            assert mark != spec and len(v["inner"]) == 10
            data[t] = [a+b for a,b in zip(data[t],v["contact"]+[sum(map(Q,v["inner"]))],strict=True)]
        assert len(data) == 5 and all(v == set(range(7))-{mark} for v in labels.values())
        assert all(mod(v) == 0 for v in angular(data,4,False))
        col = angular(data,2 if mark == 6 else 1,False)
        assert list(map(mod,col)) == raw["projected"]
        row = [a+b for a,b in zip(row,col,strict=True)]
    wall = Q(read(A/"A0011-wall-audit.json")["total"])
    assert wall == 4096
    field = list(map(mod,row[:8]+[row[8]+row[9]+wall]))
    assert field == new["full_first_higher"]
    chosen_rows = [old[i] for i in (0,1,2,4)] + [field]
    det = mod(eliminate([[r[i] for i in (1,2,3,4,0)] for r in chosen_rows])[2])
    residual = mod(field[-1] - sum(v*x for v,x in zip(fill,field[:8],strict=True)))
    delta = residual*pow(field[0],-1,P)%P
    assert (det,residual,delta) == (28900,15409,12830)
    return {"row_mod_65537": field, "fifth_minor":det, "residual_and_shift_mod_65537":[residual,delta],
            "denominator_row_nonzero_mod_65537":field[0], "ten_read_ranks_Q":[5,5]}


def classical():
    root = RELEASE/"2-evidence/provenance/collab/certificates"
    with ZipFile(root/"order3-centered-separation/order3-centered-separation.zip") as z:
        observations = json.loads(gzip.decompress(z.read("morning-affine-tests.json.gz")))["rows"]
    with ZipFile(root/"order3-diagnostics/ordinary-transfer/D9-ordinary-ten-wave.zip") as z:
        fixed = json.loads(gzip.decompress(z.read("d9-fixed-inputs.json.gz")))
        physical = [Q(v) for v in json.loads(z.read("d9-mixed-result.json"))["physical_rows"]]
    labels = [r["row"] for r in observations]
    assert labels == fixed["primitive_labels"]
    weights = dict(fixed["primitive_row_weights"])
    alpha = [int(weights.get(i,0)) for i in labels]
    def left(row, matrix):
        return [sum(a*b for a,b in zip(row,col,strict=True)) for col in zip(*matrix,strict=True)]
    a = left(alpha,[[int(x) for x in r["coeff"]] for r in observations])
    assert a == list(map(int,fixed["raw_integer_covector"])) and len(a) == 262
    relatives = left(a, fixed["relative_columns_numerator"])
    primitive = left(alpha, [list(map(Q,v)) for v in fixed["primitive_upper_columns"]])
    assert len(relatives) == 419 and len(primitive) == 11 and not any(relatives + primitive)
    scalar = sum(x*y for x,y in zip(a,physical,strict=True))
    assert scalar.denominator == 1 and scalar < 0 and scalar.numerator % 1009 == 950
    assert int(fixed["expected_source_value"]) == scalar
    target_mod = [int(160875*scalar)%p for p in (1009,1013,65537)]
    assert target_mod == [38,454,50582]
    return {"relative_upper_columns_annihilated_Q":419,"other_upper_columns_annihilated_Q":11,
            "signed_read_Q":str(scalar),"signed_read_sign":-1,"signed_read_mod_1009":950,"normalized_target_three_primes":target_mod,"support":sum(bool(t) for t in a),
            "signed_read_ascii_sha256":sha256(str(scalar).encode("ascii")).hexdigest()}


def selectors():
    # Read the integer NPY payload directly (little-endian int64 or int32).
    from ast import literal_eval
    data = (B/"B6-3321-r0-c0.npy").read_bytes()
    assert data[:6] == b"\x93NUMPY" and data[6:8] == b"\x01\x00"
    n = int.from_bytes(data[8:10],"little")
    header = literal_eval(data[10:10+n].decode("latin1").strip())
    assert header["shape"] == (24,2) and not header["fortran_order"]
    fmt = {"<i8":"<qq","<i4":"<ii"}[header["descr"]]
    masks = Counter()
    for code, coefficient in struct.iter_unpack(fmt,data[10+n:]):
        assert coefficient
        masks[tuple(sorted((code >> (8*j)) & 3 for j in range(4)))] += 1
    assert masks == {(0,1,1,1):12,(1,1,1,3):12}
    return {"empty_fourth_selector":12,"determinant_fourth_selector":12}


def run():
    old,fill = minimal()
    return {"tree":classical(), "nine_read_ranks_Q":[4,4], "nine_read_determining_det":-2796970176000,
            "nine_read_fill":list(map(str,fill)), "old_rational_target":list(map(str,[r[-1] for r in old])),
            "complete_higher":higher(old,fill), "raised_mark_only_shift":str(Q(251904,42*53248)),
            "selector_masks":selectors()}


if __name__ == "__main__":
    print(json.dumps(run(),indent=2))
