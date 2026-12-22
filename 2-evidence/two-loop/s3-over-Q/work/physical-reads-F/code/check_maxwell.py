"""insertion_map KC block vs my second variation of -(1/48) F^2 (F = dC, C raised independent components)."""
import random
from fractions import Fraction as F
from itertools import combinations
from fr_common import im
from forms import wedge, lower_form, covector, inner
random.seed(7)
ok = True
for trial in range(4):
    p = {a: random.randint(-2, 2) for a in range(11)}
    C1 = {sum(1 << i for i in s): F(random.randint(-2, 2)) for s in random.sample(list(combinations(range(11), 3)), 12)}
    C2 = {sum(1 << i for i in s): F(random.randint(-2, 2)) for s in random.sample(list(combinations(range(11), 3)), 12)}
    F1 = wedge(covector(p), lower_form(C1)); F2 = wedge(covector({a: -v for a, v in p.items()}), lower_form(C2))
    mine = -inner(F1, F2)     # polarization of -(1/2) sum_{a<b<c<d} F F
    K = im.kinetic(p, {('C', m): v for m, v in C1.items()})
    theirs = sum(v * C2.get(k, 0) for (t, k), v in K.items() if t == 'KC')
    print('S2[C] mine', mine, ' insertion_map KC pairing', theirs); ok &= mine == theirs
print('Maxwell Hessian agreement:', ok)
