"""Exact normalized source, boundary tests in the released graph module, and normal averaging.

The full ambient lower functional is defined by the pivot construction and the
stationary kernel lemma. This replay does not enumerate the full lower space.
Run with -B from any directory. All project inputs are opened read-only.
"""
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from math import comb, factorial, prod
from pathlib import Path
import gzip
import json
from A0012_adjoint_circuit import minor_adjoint
from A0012_graph_adjoint import TRACK, CERT, verify_detector_support, loadzip, np, fmpq_mat, fmpz_mat, ZipFile

WORK=TRACK/'work'
ARCHIVE=TRACK.parents[1]/'vendor/Codex/I8-allorder/night-rank4'


def dense_row(width,support):
    values=dict(support)
    assert len(values)==len(support) and all(0<=i<width for i in values)
    return fmpq_mat([[values.get(i,0) for i in range(width)]])


def source():
    data,ell=verify_detector_support.primary()
    with ZipFile(CERT/'order3-centered-separation/order3-centered-separation.zip') as stream:
        loc=loadzip(stream,'local-data.json.gz')
        cert=loadzip(stream,'gram-affine-matrix-cert.json')
        primitive=loadzip(stream,'cheap-parent-covectors.json.gz')
    with np.load(ARCHIVE/'gram-common-factor-6.npz') as env:
        common=env['mat']
    with np.load(ARCHIVE/'gram-affine-ward-6.npz') as env:
        affine=env['mat']
    stacked=np.vstack([common,affine])
    selected=[int(i) for i in cert['rows']]
    rows=fmpq_mat(stacked[selected].tolist())
    label_row=dict(data['primitive_row_weights'])
    u=fmpq_mat([[int(label_row.get(i,0)) for i in data['primitive_labels']]])
    a=u*fmpq_mat(ell)
    assert a==fmpq_mat([[int(x) for x in data['raw_integer_covector']]])
    # Rebuild the transposition directly from the released parent transfer and
    # independently verify the archived rational coefficients on all columns.
    encoded=gzip.decompress((WORK/'A0012-graph-adjoint-coefficients.json.gz').read_bytes())
    adj=json.loads(encoded)
    F=fmpq_mat(loc['parent'])
    G=fmpq_mat(loc['binary'])
    w=(u*fmpq_mat(primitive['num']))/primitive['den']
    assert w==dense_row(F.nrows(),adj['parent'])
    defect_dict=dict(adj['common_or_affine'])
    y=fmpq_mat([[defect_dict.get(i,0) for i in selected]])
    assert y*rows==a*G-w*F and G.ncols()==787
    classical=fmpq_mat([[x] for x in data['reference_coordinates']])
    initialized=fmpq_mat([[int(x)] for x in data['mixed_numerators']])/data['mixed_denominator']
    assert G*classical==fmpq_mat([[x] for x in data['raw_D_reference']])
    scale=(a*(initialized-G*classical))[0,0]
    assert str(scale)==adj['source_scale']==data['expected_source_value']
    assert str((a*initialized-w*F*classical-y*rows*classical)[0,0]/scale)=='1'
    homogeneous=u*fmpq_mat(data['primitive_upper_columns'])
    assert not any(homogeneous.entries()) and not any((a*fmpq_mat(data['relative_columns_numerator'])).entries())
    # The exact same pivot prescription as the full functional, on eleven
    # public graph directions plus its physical inhomogeneous source.
    base=fmpq_mat(F.tolist()+rows.tolist())
    cols=[int(i) for i in cert['cols'][::40]]
    lower_source=base*classical
    lower=fmpq_mat([[base[i,j] for j in cols]+[lower_source[i,0]] for i in range(base.nrows())])
    ag=a*G
    raw=[ag[0,j] for j in cols]+[(a*initialized)[0,0]]
    f,I,J,_=minor_adjoint(lower,raw,scale)
    values=[str(f(raw[j],[lower[i,j] for i in range(lower.nrows())])) for j in range(lower.ncols())]
    assert values==['0']*11+['1']
    return dict(raw_reference=str(scale),source_sha256=sha256(str(scale).encode()).hexdigest(),
                paired_normalized_reference='1',graph_identity_columns=G.ncols(),
                homogeneous_primitive_columns=homogeneous.ncols(),
                relative_columns=len(data['relative_columns_numerator'][0]),
                reduced_Q_readings=values,reduced_lower_rows=I,reduced_columns=J,
                checked_transposition_sha256=sha256(encoded).hexdigest())


def wick(exponents,d=11,nu=1):
    if any(x%2 for x in exponents):return Q(0)
    r=sum(exponents)//2
    return Q(nu**r*prod(prod(range(1,x,2)) for x in exponents),prod(d+2*j for j in range(r)))


def by_laplacian(exponents,d=11,nu=1):
    # Delta^r P(0) for the given monomial and a diagonal positive metric.
    if any(x%2 for x in exponents):return Q(0)
    h=[x//2 for x in exponents];r=sum(h)
    lap=factorial(r)*prod(factorial(x) for x in exponents)//prod(factorial(k) for k in h)
    return Q(nu**r*lap,2**r*factorial(r)*prod(d+2*j for j in range(r)))


def normal_average():
    checked=0
    for exps in product(range(8),repeat=4):
        for nu in (1,-1):
            answer=wick(exps,nu=nu)
            assert answer==by_laplacian(exps,nu=nu)
            # Inserts n.n into the same monomial, including unused directions.
            full=exps+(0,)*7
            with_norm=sum(wick(tuple(e+2*(k==i) for k,e in enumerate(full)),nu=nu) for i in range(11))
            assert with_norm==nu*answer
            checked+=1
    # Noncovariant polynomial that a fixed static clock reads as zero on a
    # transverse unit vector. The invariant extension reads it as 1/11.
    vals=[wick((2,)),wick((4,)),wick((2,2)),wick((2,2,2))]
    assert vals==[Q(1,11),Q(3,143),Q(1,143),Q(1,2145)]
    return dict(moment_and_sphere_identity_tests=checked,dimension=11,
                diagonal_real_form_unit_tests=[str(x) for x in vals],
                noncovariant_test={'fixed_orthogonal_clock':'0','averaged':'1/11'})


if __name__=='__main__':
    print(json.dumps(dict(source=source(),normal_average=normal_average()),indent=2))
