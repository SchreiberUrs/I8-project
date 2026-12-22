"""Combine G2's four reads with the already-checked s_mu, s_gamma, v (not recomputed here)."""
from fractions import Fraction as F
import g2common
import insertion_map as im
smu, sg, v = F(-1, 4), F(-1, 8), F(-1, 64)
kW, E, geo, J, Kr = F(-1, 4), F(-1, 2), F(2), F(1), F(-8)      # G2 reads (K_read per beta*kappa_seed)
W = kW*smu*sg/v; G = E*smu**2*sg/(geo*v); U = J*sg**3/v; K5 = Kr*smu**4*sg/v
print('W =', W, ' G =', G, ' U =', U, ' K5 =', K5, '* beta kappa')
X = K5**3 * W**12 / (G**12 * U)
print('K5^3 W^12/(G^12 U) =', X, '* (beta kappa)^3  (c = this/(hbar^2 T); hbar, T not recomputed)')
print('sign-flip invariance: (-K5)^3/(-U) / (K5^3/U) =', ((-K5)**3/(-U))/(K5**3/U))
# Y identity at the stage-7/8 packet momentum p5 = -(e1+e2+e3+e4)
p = {0: -1, 1: -1, 2: -1, 3: -1}
terms = [(1, im.include('g', p, {4: 1}, 48))]
src = {k: x for k, x in terms[0][1].items() if k[0] == 'KP'}
for j in range(4):
    c = 4*(-1)**(j+1)*p[j]
    terms.append((c, im.include('m', p, {4: 1}, 15 ^ (1 << j))))
terms.append((F(-1, 2), im.include('n', p, 1, 0)))
Y = {}
for c, st in terms:
    for k, x in st.items(): Y[k] = Y.get(k, 0) + c*x
Y = {k: x for k, x in Y.items() if x}
print('gamma(e5,48) at p5: KP entries', len(src), 'values', sorted(set(src.values())))
print('I1 Y at p5 =', Y)
