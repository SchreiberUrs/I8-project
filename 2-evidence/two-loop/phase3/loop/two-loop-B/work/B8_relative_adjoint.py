"""Characteristic-polynomial formula for the full relative adjoint. Replay on released nontrivial coefficient blocks.
M and o are integer coordinate columns after choosing units. Normalization accepts any nonzero rational c.
"""
from B8_upper_cost import W, PACK, SEP, ZipFile, fmpz_mat, json, gzip, sha256, Q, content, num
from pathlib import Path
from math import gcd

def column_vector(xs):
    return fmpz_mat([[x] for x in xs])

def adjoint(M,o):
    """Return integer weights w and a nonzero d with w^t M=0 and w^t o=d."""
    mt=M.transpose()
    gram=mt*M if M.ncols()<M.nrows() else M*mt
    coeff=[int(x) for x in gram.charpoly().coeffs()]
    start=next(j for j,c in enumerate(coeff) if c)
    h=coeff[start:]
    w=h[-1]*o
    for c in reversed(h[:-1]):
        w=M*(mt*w)+c*o
    weights=content([int(w[i,0]) for i in range(w.nrows())])
    w=column_vector(weights)
    d=int((w.transpose()*o)[0,0])
    if not d:raise ValueError('Source lies in the image in these coordinates')
    assert (w.transpose()*M)==fmpz_mat(1,M.ncols())
    if d<0:w=-w;d=-d
    return w,d,len(h)-1

def main():
    with ZipFile(PACK) as z:
        f=json.loads(gzip.decompress(z.read('d9-fixed-inputs.json.gz')))
    with ZipFile(SEP) as z:
        tt=json.loads(gzip.decompress(z.read('morning-affine-tests.json.gz')))['rows']
    assert f['primitive_labels']==[r['row'] for r in tt]
    L=fmpz_mat([r['coeff'] for r in tt])
    B=fmpz_mat(f['relative_columns_numerator'])
    assert L*B==fmpz_mat(42,419)
    rows=[content(num([Q(v) for v in col])) for col in zip(*f['primitive_upper_columns'])]
    M=fmpz_mat(rows).transpose()
    o=L*column_vector([int(v) for v in f['mixed_numerators']])
    w,d,r=adjoint(M,o)
    assert r==10
    raw=w.transpose()*L;assert raw*B==fmpz_mat(1,419)
    # Check a constrained presentation on the same source. The last candidate column
    # equals o in observed coordinates and an extra exact equation forbids its use.
    augmented=fmpz_mat([[int(M[i,j]) for j in range(11)]+[int(o[i,0])] for i in range(42)]+[[0]*11+[1]])
    target=column_vector([int(o[i,0]) for i in range(42)]+[0])
    w2,d2,r2=adjoint(augmented,target)
    assert r2==11 and int((w2.transpose()*target)[0,0])==d2
    # A common scale of the observed source numerator is recorded for testing rational cochains.
    dest=W/'B8-relative-adjoint.json'
    weights=[str(w[i,0]) for i in range(42)]
    dest.write_text(json.dumps(dict(primitive_weights=weights,denominator=str(d),
        source_numerator_unit=str(f['mixed_denominator']),physical_upper_rank=r,augmented_rank=r2,
        normalized_source='1',augmented_normalized_source='1',relative_kills=419,primitive_upper_kills=11,
        inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),W/'B8_upper_cost.py',PACK,SEP)}),
        separators=(',',':'))+'\n')
    print('verified characteristic-polynomial adjoints at ranks',r,r2,'normalized source 1',sha256(dest.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':
    main()
