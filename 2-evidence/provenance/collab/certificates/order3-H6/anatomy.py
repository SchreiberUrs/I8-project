"""Exact local constraint flags and the restriction of the 950 covector.
Run from any directory with NumPy and python-flint. Inputs are read from sibling packets.
"""
import gzip
import io
import json
import sys
import zipfile
from pathlib import Path
from fractions import Fraction

import numpy as np
from flint import fmpq_mat as Q, fmpz_mat as Z, nmod_mat

HERE = Path(__file__).resolve().parent
CERT = HERE.parent
D = CERT / "order3-diagnostics"
P = 1009

def payload(packet, member):
    with zipfile.ZipFile(packet) as archive:
        return archive.read(member)

def read(packet, member):
    data = payload(packet, member)
    return json.loads(gzip.decompress(data) if member.endswith(".gz") else data)

def sub(matrix, rows, cols):
    return Z([[matrix[i,j] for j in cols] for i in rows])

def mod(matrix):
    return nmod_mat([[int(v) % P for v in row] for row in matrix.tolist()], P)

def piv(matrix):
    reduced, rank = matrix.rref()
    cols = []
    col = 0
    for i in range(rank):
        while not reduced[i,col]:
            col += 1
        cols.append(col)
        col += 1
    return cols

def rank_proof(matrix):
    """Minor for the lower bound, exact interpolation of the remaining columns for the upper."""
    reduced = mod(matrix)
    cols = piv(reduced)
    rows = piv(reduced.transpose())
    free = sorted(set(range(matrix.ncols())) - set(cols))
    square = sub(matrix, rows, cols)
    det = int(mod(square).det())
    assert det
    coefficients = Q(square).solve(Q(sub(matrix, rows, free)), algorithm="dixon")
    nums, den = coefficients.numer_denom()
    all_rows = list(range(matrix.nrows()))
    assert sub(matrix, all_rows, cols) * nums == sub(matrix, all_rows, free) * den
    return dict(rank=len(cols), prime=P, minor=det, rows=rows, cols=cols)

def strings(matrix):
    return [str(x) for x in matrix.entries()]

def assemble():
    sep = CERT / "order3-centered-separation" / "order3-centered-separation.zip"
    independent = CERT.parent / "order2" / "replays" / "order3-separation-independent.zip"
    d2 = D / "D2-audit.zip"
    d4 = D / "D4-audit.zip"
    raw = read(sep, "local-data.json.gz")
    graph = Z(raw["binary"])
    parent = Z(raw["parent"])
    particular = Q([[q] for q in raw["particular"]])
    dual = read(d2,"d2-source-only-dual.json")
    a = Z([list(map(int,dual["raw_integer_covector"]))])
    value = a * graph
    assert sum(bool(v) for v in value.entries()) == 779
    source = (Q(value) * particular)[0,0]
    assert str(source) == dual["value"] and int(source) % P == 950
    loc = read(sep,"gram-affine-matrix-cert.json")
    K = Z(787,364)
    for i,(idx,(den,terms)) in enumerate(zip(loc["rem"],loc["rhs"])):
        K[idx,i] = den
        for j,coef in terms:
            K[loc["cols"][j],i] = -coef
    cm = np.load(io.BytesIO(payload(independent,"rank4-input/gram-common-factor-6.npz")))
    wm = np.load(io.BytesIO(payload(independent,"rank4-input/gram-affine-ward-6.npz")))
    C = Z(cm["mat"].tolist())
    W = Z(wm["mat"].tolist())
    assert C*K == Z(140,364) and W*K == Z(825,364)
    assert Q(W)*particular == Q(825,1)
    assert Q(C)*particular == Q([[str(Fraction(-int(x),10*int(cm["den"])))] for x in cm["tar"]])
    # K has a diagonal nonsingular free block: pivot columns span each row matrix's image.
    cp = rank_proof(sub(C,range(140),loc["cols"]))
    wp = rank_proof(sub(W,range(825),loc["cols"]))
    stack = Z(C.tolist()+W.tolist())
    joint_minor = int(nmod_mat(sub(stack,loc["rows"],loc["cols"]).tolist(),31).det())
    assert joint_minor == 16
    print("ranks C,W,both",cp['rank'],wp['rank'],423,flush=True)
    section = read(d2,"d2-section-columns.json")
    offsets = Q(section["local_scalar_lifts"])
    plane = Q(C)*offsets
    assert Q(W)*offsets == Q(825,11)
    plane_num,_ = plane.numer_denom()
    plane_rank = rank_proof(plane_num)
    kv = value*K
    witness_index = next(i for i,v in enumerate(kv.entries()) if v)
    # Every local solution with arbitrary allowed plane data has form Kx + offsets*u.
    # Compute the actual eleven global columns in that local chart using independent parent evaluations.
    words = read(d2,"d2-spin-rows.json.gz")["ordinary"]
    lifts = read(d2,"d2-unit-lifts.json.gz")
    traces = -Q(Z(words) * Z([[int(v) for v in row] for row in lifts["nums"]])) / (8*int(lifts["den"]))
    coord = Q(parent*K).solve(traces-Q(parent)*offsets,algorithm="dixon")
    upper = offsets+Q(K)*coord
    assert Q(parent)*upper == traces and Q(value)*upper == Q(1,11)
    ell = Z([row["coeff"] for row in read(sep,"morning-affine-tests.json.gz")["rows"]])
    assert Q(ell*graph)*upper == Q(section["primitive_constraint_columns"])
    E = Z(read(d4,"d4-inputs/morning-local-separators.json.gz")["parent"])
    Y = Z(read(d4,"d4-inputs/morning-parent-matrix.json.gz")["n"])
    yrec = read(d4,"d4-intersection/parent-image.json.gz")
    yr,yc = yrec["rows"], yrec["cols"]
    yminor = sub(Y,yr,yc)
    assert int(mod(yminor).det()) == yrec["minor"] != 0
    # Exact annihilator of im(Y), using its certified rank and explicit pivot minor.
    other_rows = [i for i in range(364) if i not in set(yr)]
    ytest = Q(yminor.transpose()).solve(Q(sub(Y,other_rows,yc)).transpose(),algorithm="dixon").transpose()
    assert ytest * Q(sub(Y,yr,range(419))) == Q(sub(Y,other_rows,range(419)))
    # An alternative saturation test that does not use the binary or any
    # common-factor offset for the tested lifts. Change coordinates on actual
    # sparse parent observations by E*(F*K)^(-1), then kill im(Y).
    FKm=mod(parent*K)
    tn,td=traces.numer_denom()
    transported=mod(E)*FKm.inv()*mod(tn)*pow(int(td)%P,-1,P)
    def select_obs(indices):
        return nmod_mat([[int(transported[i,j]) for j in range(11)] for i in indices],P)
    reduced_ytest=mod(sub(Y,other_rows,yc))*mod(yminor).inv()
    observed=select_obs(other_rows)-reduced_ytest*select_obs(yr)
    selected_observed=piv(observed.transpose())
    # Coordinates modulo the relative image consist of the plane jet plus the
    # E-evaluated free-coordinate remainder modulo Y. This formula works on offsets too.
    Efree = Q([[upper[free,j]/K[free,i] for j in range(11)] for i,free in enumerate(loc["rem"])])
    ep = Q(E)*Efree
    extra = Q([[ep[i,j] for j in range(11)] for i in other_rows])-ytest*Q([[ep[i,j] for j in range(11)] for i in yr])
    local_quotient = Q(plane.tolist()+extra.tolist())
    binary_quotient = Q(section["primitive_constraint_columns"])
    flags = {}
    for name,indices in [('strict_zero',list(range(1,10))),('plane_zero',[10]),
                         ('strict_extra_plus_zero_strict',list(range(1,11))),('all',list(range(11)))]:
        pick = lambda m: Q([[m[i,j] for j in indices] for i in range(m.nrows())])
        flags[name] = dict(local_increment=pick(local_quotient).rank(), binary_increment=pick(binary_quotient).rank())
    # Split the raw covector in a specified basis adapted to W and C. "Parts"
    # of a covector are basis dependent, whereas rank on a subspace is intrinsic.
    pos = loc["cols"]
    wi,wr = wp["cols"],wp["rows"]
    wd = [i for i in range(len(pos)) if i not in set(wi)]
    Wp = sub(W,wr,pos)
    lift = Q(sub(Wp,range(len(wr)),wi)).solve(Q(sub(Wp,range(len(wr)),wd)),algorithm="dixon")
    N = Q(423,len(wd))
    for j,idx in enumerate(wd):
        N[idx,j]=1
        for i,k in enumerate(wi):N[k,j]=-lift[i,j]
    assert Q(sub(W,range(825),pos))*N==Q(825,11)
    vp=Q([[value[0,i] for i in pos]])
    vward=Q([[vp[0,i] for i in wi]])
    vplane=vp*N
    # At W=0 the quotient modulo K is detected by the eleven C-coordinates.
    # Subtract K times the free entries from each lift before reading its residual pivot entries.
    T=upper-Q(K)*Efree
    coordplane=Q([[T[pos[i],j] for j in range(11)] for i in wd])
    assert N*coordplane==Q([[T[i,j] for j in range(11)] for i in pos])
    pn,_=coordplane.numer_denom()
    pc=piv(mod(pn));pr=piv(mod(pn).transpose())
    assert len(pc)==len(pr)==plane_rank['rank']
    absent=[i for i in range(11) if i not in pr]
    visible=Q([[coordplane[i,j] for j in pc] for i in range(11)])
    planeparts=dict(ward_complement_graphs=[pos[i] for i in wi], ward_complement=strings(vward),
                    plane_free_pivot_graphs=[pos[i] for i in wd], full_plane_quotient=strings(vplane),
                    physical_plane_columns=pc, physical_plane_part=strings(vplane*visible),
                    missing_plane_indices=absent, missing_plane_part=[str(vplane[0,i]) for i in absent],
                    convention="canonical stacked pivot graph axes, Ward free coordinates, physical unit-plane columns plus complementary coordinate axes")
    # Solve only one transposed system for all 419 relative contractions.
    row_on_parent = Q(E.transpose()).solve(Q(kv.transpose()),algorithm="dixon").transpose()
    assert row_on_parent*Q(Y) == Q(1,419)
    ten = sub(ell,range(10),range(262))*graph*K
    ten_on_parent = Q(E.transpose()).solve(Q(ten.transpose()),algorithm="dixon").transpose()
    assert ten_on_parent*Q(Y)==Q(10,419)
    # Relative compatibility of a general zero-plane trace Kx is measured in 73 parent coordinates.
    # z=(Ex)_rest - ytest*(Ex)_pivot.  The pulled-back functional is b*z.
    b = Q([[row_on_parent[0,i] for i in other_rows]])
    er = Q(sub(E,other_rows,range(364)))
    ei = Q(sub(E,yr,range(364)))
    assert b*(er-ytest*ei)==Q(kv)
    # On opening all physical data, the zero-plane combinations of the eleven lifts
    # project to one line in these 73 coordinates. Pick actual exact basis vectors
    # for ker(C*upper); verify that the same functional annihilates the surviving line.
    ker, nullity = plane_num.nullspace()
    coeff = Q(sub(ker,range(11),range(nullity)))
    zextra = extra*coeff
    assert plane*coeff==Q(140,nullity) and zextra.rank()==1 and b*zextra==Q(1,nullity)
    col = next(j for j in range(nullity) if any(zextra[i,j] for i in range(len(other_rows))))
    idx = next(i for i in range(len(other_rows)) if zextra[i,col])
    normalized = [str(zextra[i,col]/zextra[idx,col]) for i in range(len(other_rows))]
    out=dict(plane_pivots_in_stacked_pivot_chart=cp, ward_pivots_in_stacked_pivot_chart=wp,
             stacked_rank=423,stacked_minor_mod31=joint_minor, plane_data_rank=plane_rank['rank'],
             local_flag_parts=planeparts, raw_covector=strings(value), homogeneous_covector=strings(kv), local_offsets=strings(Q(value)*offsets),
             nonzero_in_787=sum(bool(t) for t in value.entries()), nonzero_in_364=sum(bool(t) for t in kv.entries()),
             free_index=witness_index, free_graph=loc['rem'][witness_index], free_value=str(kv[0,witness_index]), free_value_mod1009=int(kv[0,witness_index])%P,
             free_graph_terms=[[i,int(K[i,witness_index])] for i in range(787) if K[i,witness_index]],
             fixed_particular_value=str(source), fixed_particular_mod1009=int(source)%P,
             parent_relative_rank=len(yc), upper_flags=flags, parent_quotient_rows=other_rows,
             parent_quotient_covector=strings(b), quotient_support=sum(bool(t) for t in b.entries()),
             free_data_extra_line=normalized, free_data_pivot=idx, exact_relative_zeros=419,exact_unit_lift_zeros=11, direct_primitive_upper_identities=42*11,
             strict_free_relative_identities=10*419,
             raw_parent_quotient_indices=selected_observed,
             raw_parent_observations_mod1009=[[int(observed[i,j]) for j in range(11)] for i in selected_observed])
    print({k:v for k,v in out.items() if k in ('plane_data_rank','nonzero_in_364','free_index','free_value_mod1009','upper_flags')},flush=True)
    return out

if __name__ == "__main__":
    receipt = HERE/"anatomy.json"
    result = assemble()
    if "--write" in sys.argv:
        receipt.write_text(json.dumps(result,indent=1)+"\n", encoding="utf-8")
    else:
        assert json.loads(receipt.read_bytes()) == result
    print("H6 anatomy verified")

