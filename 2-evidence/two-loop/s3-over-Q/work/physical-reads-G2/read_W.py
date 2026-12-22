"""G2 read of kappa_W: mu-gamma pairing on unit component ghosts per unit spectator volume.
(a) full Darboux pairing omega(I_J mu, I_Jc gamma) at h=0,k=0 over all 64 splits;
(b) own Rarita-Schwinger bilinear S_RS = -(i/2) psibar G^{mnl} d_n psi_l, psibar = -iB, psi = rP, r^2=-2,
    on the P components of I_{b4b5}(mu=f5) and I_{b1b2b3}(gamma=e5), remaining derivative along t."""
from fractions import Fraction as F
import g2common as g
import insertion_map as im

mu, ga = {4: 1}, {4: 1}          # mu = f5 (c^{z5}), gamma = e5 (c_{1,z5})
h0 = {}
def omega_parts(X, Y):
    a = b = 0
    for (t, key), v in X.items():
        if not t.startswith('K'): a += v*Y.get(('K'+t, key), 0)
        else: b += v*Y.get((t[1:], key), 0)
    return a, b

print('(a) Darboux pairing over splits (J = mask on mu, complement on gamma):')
res = {}
for J in range(64):
    X = im.include('m', h0, mu, J); Y = im.include('g', h0, ga, 63 ^ J)
    a, b = omega_parts(X, Y)
    if a or b: res[J] = (a, b)
for J, (a, b) in sorted(res.items()):
    print('  J=%2d %s  field.source %s  source.field %s' % (J, format(J, '06b')[::-1], a, b))

# (b) own RS bilinear
def Pcomp(st):
    out = {}
    for (t, key), v in st.items():
        if t == 'P':
            a, n = key; out.setdefault(a, {})[n] = out.setdefault(a, {}).get(n, 0) + v
    return out
Xm = im.include('m', h0, mu, (1 << 3) | (1 << 4))
Yg = im.include('g', h0, ga, 7)
P1, P2 = Pcomp(Xm), Pcomp(Yg)
print('(b) P of I_{b4b5}(mu):', P1)
print('    P of I_{b1b2b3}(gamma):', P2)
print('    blocks mu lift', sorted({k[0] for k in Xm}), ' gamma lift', sorted({k[0] for k in Yg}))
def rs(Pa, Pb, kdir=10):
    """-B(Pa^a, Gamma_{a k b} Pb^b) summed; lower-index gammas Gamma_axis = gam(axis)"""
    tot = 0
    for a, sa in Pa.items():
        for b, sb in Pb.items():
            if len({a, kdir, b}) < 3: continue
            tot += -g.Bpair(sa, g.gamma_antisym([a, kdir, b], sb))
    return tot
x12 = rs(P1, P2); x21 = rs(P2, P1)
r2 = -2
print('    -B(P1, G_{a t b} P2) =', x12, ';  -B(P2, G_{a t b} P1) =', x21)
print('    symmetrized S_RS(psi1,psi2) with psi=rP, d psi2 -> +t, d psi1 -> -t: r^2 * (x12 - x21)/2 =', F(r2*(x12 - x21), 2))
print('    unsymmetrized r^2 * x12 =', r2*x12)
# compare with the insertion map's RS Hessian (primitive) as a consistency check of my bilinear
K = im.kinetic({}, {('P', (a, n)): v for a, sp in P2.items() for n, v in sp.items()}, 10)
hess = sum(v*K.get(('KP', (a, n)), 0) for a, sp in P1.items() for n, v in sp.items())
print('    insertion-map Hessian contraction P1 . K_t(P2) =', hess, ' (should be 2 * B(P1,G dP2) = -2*x12 =', -2*x12, ')')
