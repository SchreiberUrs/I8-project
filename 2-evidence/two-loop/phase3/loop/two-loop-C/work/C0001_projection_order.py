"""C1.1 (track C): projection order for Cartan-supported data on A's Artinian section.

On A's rational nine-plane U (A0016_finite_model, seed 2) restrict
  (i)  the 11 pure-spinor quadrics  (lambda gamma^a lambda)        -> ring A = R|_U (A's model);
  (ii) the 66 very-pure quadrics    (lambda gamma^a lambda),(lambda gamma^{ab} lambda) -> C|_U.
Exact ranks over Q. If the 66 restricted quadrics span all of Sym^2(U*) (dim 45), then
C (x) S_U = C/(l)C = S_U/m^2: every Cartan-supported datum of lambda-degree >= 2 (in particular the
degree-six Cartan coefficient C_6 of the relative trace C(6)[-7] -> R) is annihilated by restricting
first; it can only reach A through Koszul degree 7, i.e. through the relative trace.
"""
import os as _os, sys as _sys
_A = _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..', 'two-loop-A', 'work')
if _os.path.isdir(_A):
    _sys.path.insert(0, _os.path.abspath(_A))   # A's fixture modules, read-only

import json, hashlib
from fractions import Fraction
from itertools import combinations
from A0016_geometry import DIM, gamma, pairing, blade, rref
from A0016_finite_model import frame, N

def sym_quadric(form_xy, cols):
    row = []
    for i in range(N):
        for j in range(i, N):
            x = form_xy(cols[i], cols[j])
            y = form_xy(cols[j], cols[i])
            assert x == y, "bilinear not symmetric"
            row.append(Fraction(x, 2) if i == j else Fraction(x))
    return row

def main():
    cols = frame(2)
    vec = [sym_quadric(lambda u, v, a=a: pairing(u, gamma(a, v)), cols) for a in range(11)]
    biv = [sym_quadric(lambda u, v, a=a, b=b: pairing(u, blade(a, b, v)), cols)
           for a, b in combinations(range(11), 2)]
    r11 = len(rref(vec, 45)[1])
    r66 = len(rref(vec + biv, 45)[1])
    rbiv = len(rref(biv, 45)[1])
    # sanity: the bivector forms are symmetric bilinear forms on spinors (checked in sym_quadric)
    out = dict(nine_plane_seed=2, Sym2_dimension=45,
               rank_11_vector_quadrics_on_U=r11, rank_55_bivector_quadrics_on_U=rbiv,
               rank_all_66_very_pure_quadrics_on_U=r66,
               C_restricted_Hilbert_function=[1, 9] + ([0] if r66 == 45 else ['>0']),
               A_Hilbert_function_from_A16=[1, 9, 34, 66, 66, 34, 9, 1],
               consequence=("restriction-first annihilates every Cartan-supported coefficient of "
                            "lambda-degree >= 2 (incl. C_6, dim 674817); only Koszul degree 7 "
                            "(relative trace) reaches the socle of A") if r66 == 45 else "rank deficit")
    print(json.dumps(out, indent=1))
    return out

if __name__ == '__main__':
    main()
