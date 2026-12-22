"""Transpose the fixed D9 upper row onto source-resolved charged-trace graph tests.

No ambient counterterm completeness is asserted by the 787 graph identities.
Run in track A with -B. The original affine sampled-jet matrices are read only.
"""
import gzip
import hashlib
import json
from pathlib import Path
import sys
from fractions import Fraction
from zipfile import ZipFile

import numpy as np
import physical_gravitino_cut
from flint import fmpz_mat, fmpq_mat

TRACK = Path(__file__).resolve().parents[1]
PROJECT = TRACK.parents[1]
CERT = PROJECT.parent / "I8/2-evidence/provenance/collab/certificates"
STRATEGY = PROJECT / "work/two-loop-strategy"
sys.path.insert(0, str(STRATEGY))
import verify_detector_support

def loadzip(z, member):
    data = z.read(member)
    if member.endswith(".gz"):
        data = gzip.decompress(data)
    return json.loads(data)

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def packed(row):
    return [(i, str(row[0,i])) for i in range(row.ncols()) if row[0,i]]

def main():
    if any((folder / flag).exists() for folder in [TRACK, TRACK.parent] for flag in ["STOP","PAUSE"]):
        raise SystemExit("control file")
    original = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[3]/"vendor/Codex/I8-allorder/night-rank4"
    d, ell = verify_detector_support.primary()
    archive = CERT/"order3-centered-separation/order3-centered-separation.zip"
    with ZipFile(archive) as z:
        local = loadzip(z,"local-data.json.gz")
        transfer = loadzip(z,"cheap-parent-covectors.json.gz")
        cert = loadzip(z,"gram-affine-matrix-cert.json")
        labels = loadzip(z,"cheap-parent-labels.json")
    assert d["binary_matrix"] == local["binary"]
    assert d["primitive_labels"] == transfer["rows"]
    weights = dict((i,int(w)) for i,w in d["primitive_row_weights"])
    u = fmpz_mat([[weights.get(i,0) for i in d["primitive_labels"]]])
    a = fmpz_mat([[int(x) for x in d["raw_integer_covector"]]])
    assert a == u * fmpz_mat(ell)
    F = fmpz_mat(local["parent"])
    G = fmpz_mat(local["binary"])
    w = u * fmpz_mat(transfer["num"])
    b = transfer["den"]
    delta = b*(a*G) - w*F
    common = original/"gram-common-factor-6.npz"
    aff = original/"gram-affine-ward-6.npz"
    with np.load(common) as f:
        cm = f["mat"]
    with np.load(aff) as f:
        wm = f["mat"]
    m = np.vstack((cm,wm))
    selected = [int(i) for i in cert["rows"]]
    H = m[selected,:]
    piv = cert["cols"]
    # This determinant is used only for pivot nonsingularity. All 787 equalities
    # are multiplied back exactly, including the 364 complementary columns.
    small = fmpz_mat(H[:,piv].T.tolist())
    r = fmpz_mat([[delta[0,j]] for j in piv])
    y = fmpq_mat(small).solve(fmpq_mat(r),algorithm="dixon").transpose()
    assert y*fmpq_mat(H.tolist()) == fmpq_mat(delta)
    w = fmpq_mat(w)/b
    y = y/b
    assert fmpq_mat(a*G) == w*fmpq_mat(F) + y*fmpq_mat(H.tolist())
    ref = fmpq_mat([[s] for s in d["reference_coordinates"]])
    assert fmpq_mat(G)*ref == fmpq_mat([[s] for s in d["raw_D_reference"]])
    mix = fmpq_mat([[int(x)] for x in d["mixed_numerators"]])/d["mixed_denominator"]
    scale = (fmpq_mat(a)*(mix-fmpq_mat(G)*ref))[0,0]
    assert str(scale) == d["expected_source_value"]
    # Read the normalized tree source through the transposed parent + defect row.
    norm = (fmpq_mat(a)*mix-w*(fmpq_mat(F)*ref)-y*(fmpq_mat(H.tolist())*ref))[0,0]/scale
    assert norm == 1
    upper = fmpq_mat(d["primitive_upper_columns"])
    assert not any((fmpq_mat(u)*upper).entries())
    assert not any((a*fmpz_mat(d["relative_columns_numerator"])).entries())
    parent = [(i, q) for i,q in packed(w)]
    defects = [(selected[i],q) for i,q in packed(y)]
    raw = dict(source_scale=str(scale),binary=packed(a),parent=parent,common_or_affine=defects,
               convention="a G = w F + y H. Normalize mixed minus reference by dividing by source_scale.",
               common_rows=len(cm),parent_labels_member="cheap-parent-labels.json")
    data = json.dumps(raw,separators=(",",":")).encode("ascii")
    out = TRACK/"work/A0012-graph-adjoint-coefficients.json.gz"
    content = gzip.compress(data,compresslevel=6,mtime=0)
    out.write_bytes(content)
    print(json.dumps(dict(identity_Q=787,homogeneous_uppers=430,normalized_reference_read=str(norm),
                      binary_support=len(packed(a)), parent_support=len(parent),
                      common_support=sum(k<len(cm) for k,_ in defects),
                      affine_support=sum(k>=len(cm) for k,_ in defects),
                      labels_available=len(labels),classical_source_sha256=hashlib.sha256(str(scale).encode()).hexdigest(),
                      coefficients_sha256=hashlib.sha256(data).hexdigest(),
                      inputs={str(x.name):digest(x) for x in [archive,common,aff]},
                      scope="upper nine-leg graph coefficient model, not the ambient ghost-one adjoint"),indent=2))

if __name__ == "__main__":
    main()

