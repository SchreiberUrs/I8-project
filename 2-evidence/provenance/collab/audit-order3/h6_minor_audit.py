"""Audit: reconstruct the parent/plane saturation minor from the source packets."""
import gzip
import io
import json
from itertools import combinations, permutations
from collections import Counter
from math import factorial, prod
from pathlib import Path
import sys
from zipfile import ZipFile
import numpy as np

AUDIT = Path(__file__).resolve().parent
CERT = AUDIT.parent/'certificates'
D4 = CERT/'order3-diagnostics'/'D4-audit.zip'
D2 = D4.with_name('D2-audit.zip')
NINE = CERT/'nine-leg-reference'
RANK = AUDIT.parent/'order2'/'replays'/'order3-separation-independent.zip'
SEP = CERT/'order3-centered-separation'/'order3-centered-separation.zip'
P = 1009
sys.path.insert(0,str(Path.home()/'Documents'/'Codex'/'I8-allorder'/'morning-libs'))
from flint import fmpz_mat as Z, fmpq_mat as Q, nmod_mat as M

def blob(path, member):
    with ZipFile(path) as z:
        data=z.read(member)
    return gzip.decompress(data) if member.endswith('.gz') else data

def get(path,member):
    return json.loads(blob(path,member))

def mod(A):
    A=Q(A)
    numer,den=A.numer_denom()
    return M([[int(i)%P for i in row] for row in numer.tolist()],P)*pow(int(den),-1,P)

def at(A, rows, cols):
    return Z([[A[i,j] for j in cols] for i in rows])

def integers(path,member):
    return [list(map(int,l.split())) for l in blob(path,member).splitlines() if l.strip()]

def plane_values(points, basis):
    # Group equal field momenta before permuting the nine labels. Sum each
    # distinct assignment with its multiplicity. The brackets use integer determinants.
    points=list(map(tuple,points))
    kinds=list(dict.fromkeys(points))
    ids=tuple(kinds.index(x) for x in points)
    tables=np.array(sorted(set(permutations(ids))),dtype=np.intp)
    minor=np.zeros([len(kinds)]*4,dtype=np.int64)
    for seq in permutations(range(len(kinds)),4):
        minor[seq]=int(Z([kinds[i] for i in seq]).det())
    assert int(np.max(abs(minor)))**6*factorial(9)<2**63
    quads=list(combinations(range(9),4))
    lookup={i:minor[tuple(tables[:,t] for t in quads[i])] for i in set(sum(basis,[]))}
    scale=prod(factorial(n) for n in Counter(ids).values())
    return [scale*int(prod(lookup[i] for i in word).sum()) for word in basis]

def data():
    A=get(SEP,'local-data.json.gz')
    spec=get(SEP,'gram-affine-matrix-cert.json')
    K=Z(787,364)
    for i,(idx,(d,terms)) in enumerate(zip(spec['rem'],spec['rhs'])):
        K[idx,i]=d
        for k,v in terms:
            K[spec['cols'][k],i]=-v
    W=Z(get(D2,'d2-spin-rows.json.gz')['ordinary'])
    lift=get(D2,'d2-unit-lifts.json.gz')
    N=Z([[int(x) for x in row] for row in lift['nums']])
    parent_values=-Q(W*N)/(8*int(lift['den']))
    return A,K,parent_values,N,lift

def run():
    # Recheck eleven positivity/data equations on their actual numerator vectors.
    A,K,T,N,lift=data()
    sel=np.frombuffer(gzip.decompress((NINE/'selected-primitive-matrix.i64.gz').read_bytes()),dtype='<i8').reshape(1394,1394)
    low=Z(sel.tolist())
    answers=Z(1394,11)
    for i in range(11): answers[1383+i,i]=int(lift['den'])
    assert low*N==answers
    marked_det=int(M((sel%P).tolist(),P).det())
    # Relative nine-leg evaluation block in the row/column order of the witness.
    top=np.load(io.BytesIO(blob(D4,'d4-inputs/true-global-contact-minor.npz')))['a']
    topdet=int(M((top%31).tolist(),31).det())
    assert top.shape==(419,419)
    desc=get(D4,'d4-inputs/true-global-contact-basis.json')
    words=integers(RANK,'rank4-input/full-exact-rank4-seeds.txt')
    raw=integers(RANK,'rank4-input/full-exact-rank4-values.txt')
    at_scalar=next(i for i in range(len(words)) if words[i:i+9]==desc['scalar_basis'])
    for col in desc['columns']:
        i=col['id']+9*(col['id']>=at_scalar)
        assert words[i]==col['word']
        d,v=col['subtract']
        for rr in raw:
            assert rr[i]*d==sum(rr[at_scalar+k]*coef for k,coef in enumerate(v))
    # Annihilating rows on the 364 raw parent measurements defined over Q.
    Y=Z(get(D4,'d4-inputs/morning-parent-matrix.json.gz')['n'])
    E=Z(get(D4,'d4-inputs/morning-local-separators.json.gz')['parent'])
    pvt=get(D4,'d4-intersection/parent-image.json.gz')
    rows,cols=pvt['rows'],pvt['cols']
    rest=sorted(set(range(364))-set(rows))
    B=at(Y,rows,cols)
    reduced_rows=[0,1,3,5,7,8,9,10,11,12]
    rr=[rest[i] for i in reduced_rows]
    H=Q(B.transpose()).solve(Q(at(Y,rr,cols).transpose()),algorithm='dixon').transpose()
    assert H*at(Y,rows,range(419))==Q(at(Y,rr,range(419)))
    FK=Z(A['parent'])*K
    V=mod(E)*mod(FK).inv()*mod(T)
    def submod(indices):
        return M([[int(V[i,j]) for j in range(11)] for i in indices],P)
    parent=submod(rr)-mod(H)*submod(rows)
    # Evaluate the scalar restricting to plane fixture 1 in the calibration basis.
    seeds=integers(NINE/'nine-leg-reference-audit.zip','project/night-rank4/positive-seeds.txt')
    ids=integers(NINE/'nine-leg-reference-audit.zip','project/night-rank4/positive-A.txt')[1]
    basis=[seeds[i] for i in ids]
    ref=json.loads((NINE/'rank4-scalar-fixtures.json').read_bytes())
    calibration=Z([plane_values(pts,basis) for pts in ref['labels']])
    assert calibration==Z(ref['values'])
    fixture=json.loads((CERT/'order3-H6'/'plane-fixtures.json').read_bytes())[1]
    h=[v for c,v in zip(*fixture[:2]) for _ in range(c)]
    target=Q([plane_values(h,basis)])
    section=get(D2,'d2-section-columns.json')
    normalized=Z(10,11)
    for i,x in enumerate(section['row_divisors'][:10]):
        normalized[i,i]=int(x)
    plane=target*Q(calibration).solve(Q(normalized))
    block=M(parent.tolist()+mod(plane).tolist(),P)
    return {'relative_mod31':topdet,'parent_plane_mod1009':int(block.det()),
            'marked_mod1009':marked_det,'relative_plane_zeros':len(raw)*419,
            'selected_parent_zeros':len(rr)*419,'parent_change_mod1009':int(mod(FK).det()),
            'Y_pivot_mod1009':int(mod(B).det()),'plane_row_mod1009':[int(v) for v in mod(plane).entries()]}

if __name__=='__main__':
    print(json.dumps(run()))
