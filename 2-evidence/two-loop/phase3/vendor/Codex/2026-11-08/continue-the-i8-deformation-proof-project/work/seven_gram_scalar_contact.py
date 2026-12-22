"""Certify the four-plane rotation test on the full label-scalar W8 space."""
from pathlib import Path
import json

import seven_hidden_jet_rotation as R


def reduce_rows(rows, size):
    from fractions import Fraction
    basis = {}
    witness = []
    for mask, values in rows.items():
        v = list(map(Fraction, values))
        for i, b in sorted(basis.items()):
            if v[i]:
                c = v[i]
                v = [x-c*y for x, y in zip(v, b)]
        pivot = next((i for i in range(size) if v[i]), None)
        if pivot is not None:
            basis[pivot] = [x/v[pivot] for x in v]
            witness.append((mask, values))
    free = [i for i in range(size) if i not in basis]
    kernel = []
    for i in free:
        x = [Fraction(0)]*size
        x[i] = 1
        for j, b in sorted(basis.items(), reverse=True):
            x[j] = -sum(a*t for a, t in zip(b[j+1:], x[j+1:]))
        kernel.append(list(map(str, x)))
    return witness, kernel


def run():
    unit, I, D, ID, starD, starI, top = R.family()
    I2 = R.wedge(I, I)
    I3 = R.wedge(I, I2)
    full = (1 << 24)-1
    starI2 = {full^k:R.sg(k, full^k)*x for k,x in I2.items()}
    names = ['1','I','D','I^2','ID','I^3','*D','*(I^2)','*I','top']
    vectors = [unit,I,D,I2,ID,I3,starD,starI2,starI,top]
    g = R.broken()
    rows = {}
    for i, v in enumerate(vectors):
        result = R.wedge(g,v)
        for m, c in v.items():
            for n, a in g.items():
                if m&n == n:
                    R.add(result,m^n,R.sg(n,m^n)*a*c)
        for m, c in result.items():
            rows.setdefault(m,[0]*len(names))[i] = c
    witness, ker = reduce_rows(rows,len(names))
    coefficients = {}
    for i, v in enumerate(vectors):
        for m, c in v.items():
            coefficients.setdefault(m,[0]*len(names))[i] = c
    independent, relations = reduce_rows(coefficients,len(names))
    assert len(independent)==10 and not relations
    print(len(witness),ker)
    assert len(ker)==1 and ker[0][5]!='0' and ker[0][-1]=='1'
    payload = dict(columns=names,rotation='wedge plus adjoint contraction',
                   row_masks_and_values=witness,kernel=ker,independence_minor=independent)
    (Path(__file__).parent/'seven-gram-scalar-contact.json').write_text(json.dumps(payload))


if __name__=='__main__':
    run()
