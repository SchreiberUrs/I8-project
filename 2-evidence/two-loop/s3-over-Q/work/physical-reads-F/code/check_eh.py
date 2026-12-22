"""Checks of my EH expansion: (i) Hessian vs insertion_map.kinetic KH block, (ii) gauge invariance of the cubic,
(iii) alternative (lowered) reading of the Einstein-test polarizations."""
import numpy as np, random
from fractions import Fraction as F
from fr_common import *
from eh_cubic import eh_density
random.seed(1)
e = lambda i: vec({i - 1: 1}); f = lambda i: vec({4 + i: 1}); t = vec({10: 1})
def rnd_vec(): return vec({a: random.randint(-2, 2) for a in range(N)})
def rnd_sym():
    M = zeros(N, N)
    for a in range(N):
        for b in range(a, N):
            v = F(random.randint(-2, 2)); M[a, b] += v
            if a != b: M[b, a] += v
    return M
# (i) Hessian: my polarized S2(H1,H2) at momenta p,-p vs sum_ab E_ab H2^ab with E from im.kinetic
ok = True
for trial in range(3):
    p = rnd_vec(); H1 = rnd_sym(); H2 = rnd_sym()
    mine = eh_density([(p, H1), (-p, H2)])
    Hd = {(a, b): H1[a, b] for a in range(N) for b in range(a, N) if H1[a, b]}
    pd = {a: p[a] for a in range(N) if p[a]}
    K = im.kinetic(pd, {('H', k): v for k, v in Hd.items()})
    theirs = sum(v * H2[a, b] for (tag, (a, b)), v in K.items() if tag == 'KH')
    print('S2 mine', mine, 'insertion_map KH pairing', theirs); ok &= (mine == theirs)
print('Hessian agreement:', ok)
# (ii) gauge invariance: replace one leg by pure gauge p(x)xi (raised sym), others TT on-shell
def outer(u, v): return np.outer(u, v)
p1, p2 = e(1), e(2); p3 = -p1 - p2
xi = f(3) + 2 * e(4)
gauge = outer(p2, xi) + outer(xi, p2)   # raised; delta H^{ab} = p^a xi^b + xi^a p^b
val = eh_density([(p1, outer(f(2), f(2))), (p2, gauge), (p3, outer(f(3), f(3)))])
print('cubic with pure-gauge middle leg (expect 0 when others on-shell TT):', val)
# (iii) lowered reading: lowered H = f2^2 etc  <=> raised e2^2
alt = eh_density([(e(1), outer(e(2), e(2))), (e(2), outer(f(3), f(3))), (-e(1) - e(2), outer(e(3), e(3)))])
print('Einstein test with polarizations read as lowered tensors:', alt)
