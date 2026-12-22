"""Angular-three quotient coordinates of the first Gram jet using the SU4 Casimir."""
from fractions import Fraction
from pathlib import Path
import json

import seven_gram_first_rotation as F
import seven_hidden_jet_rotation as R


def elementary(z,a,b):
    out = {}
    for m,x in z.items():
        if a==b:
            R.add(out,m,x*((m>>(6*a))&63).bit_count())
        else:
            for i in range(6):
                k,s = F.S.move(m,6*a+i,6*b+i)
                if s:
                    R.add(out,k,s*x)
    return out


def projection(z):
    degree = 10
    out = {m:-(Fraction(degree**2,4)+5)*x for m,x in z.items()}
    for a in range(4):
        for b in range(4):
            for m,x in elementary(elementary(z,a,b),b,a).items():
                R.add(out,m,x)
    return {m:x/16 for m,x in out.items() if x}


def run():
    root = Path(__file__).parent
    r = json.loads((root/'seven-gram-first-rotation.json').read_text())
    basis,rec = F.highest(10,2)
    masks = [F.candidates(10)[j] for j in rec['free']]
    cols=[]
    for zz in basis:
        v = projection(zz)
        assert projection(v)==v
        c = [v.get(m,0) for m in masks]
        full = {}
        for w,s in zip(basis,c):
            for m,x in w.items():
                R.add(full,m,s*x)
        assert full==v
        cols.append(c)
    assert cols[0][0]*cols[1][1]==cols[0][1]*cols[1][0]
    idx = next(i for i in range(2) if any(v[i] for v in cols))
    row = [v[idx] for v in cols]
    v = list(map(Fraction,r['rotation'][0]['kernel'][0]))
    def coefficient(p):return sum(x*y for x,y in zip(row,p))
    angular = [v[0],coefficient(v[1:3]),coefficient(v[3:5]),v[-1]]
    assert angular[0] and angular[-1]
    tests = [[-x/angular[0] if j==0 else int(j==i) for j in range(4)]
             for i,x in enumerate(angular) if i]
    assert all(not sum(a*b for a,b in zip(test,angular)) for test in tests)
    out=dict(free_masks=masks,casimir_eigenvalues=[5,21],projector_columns=[list(map(str,v)) for v in cols],
             coordinate_index=idx,degree10_functional=list(map(str,row)),
             degree14_convention='dual of the degree-10 basis',
             degree_order=[6,10,14,18],image=list(map(str,angular)),
             cokernel_tests=[list(map(str,v)) for v in tests])
    print(out,flush=True)
    (root/'seven-first-angular-coordinates.json').write_text(json.dumps(out))


if __name__=='__main__':
    run()
