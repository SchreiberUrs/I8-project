"""Independent check of the fixed Cartan-pure slice used in NOTE-B-0005-13 / A8 item 2.
Complexified 11D Clifford algebra (32x32, Pauli tensor products), charge conjugation C with
C g_a C^-1 = eta g_a^T.  For a totally null 2-plane P=<p1,p2> let R = ker(p1/) cap ker(p2/).
Checks: dim R = 8; c^T C g^mu c = 0 for all c in R (all 11 components); c^T C g^{mu nu} c =
f(c) * (p1^p2)^{mu nu} with f a nondegenerate quadratic form on R; for a pure c (f(c)=0) the
spacetime annihilator {v : v/ c = 0} has dimension 5.  Exact arithmetic over Q(i) (sympy)."""
import itertools, sympy as sp
I = sp.I
s0 = sp.Matrix([[1, 0], [0, 1]]); s1 = sp.Matrix([[0, 1], [1, 0]]); s2 = sp.Matrix([[0, -I], [I, 0]]); s3 = sp.Matrix([[1, 0], [0, -1]])
def kron(*ms):
    out = ms[0]
    for m in ms[1:]: out = sp.kronecker_product(out, m)
    return out
n = 5; gam = []
for k in range(n):
    gam.append(kron(*([s3] * k + [s1] + [s0] * (n - k - 1))))
    gam.append(kron(*([s3] * k + [s2] + [s0] * (n - k - 1))))
gam.append(kron(*([s3] * n)))
Id = sp.eye(32)
for a in range(11):
    for b in range(11):
        assert gam[a] * gam[b] + gam[b] * gam[a] == (2 if a == b else 0) * Id
# charge conjugation: try products of the symmetric or of the antisymmetric gammas
sym = [a for a in range(11) if gam[a].T == gam[a]]; asym = [a for a in range(11) if gam[a].T == -gam[a]]
C = None
for cand_set in (sym, asym):
    Cc = Id
    for a in cand_set: Cc = Cc * gam[a]
    Ci = Cc.inv()
    signs = set()
    for a in range(11):
        X = Cc * gam[a] * Ci
        if X == gam[a].T: signs.add(1)
        elif X == -gam[a].T: signs.add(-1)
        else: signs.add(None)
    if len(signs) == 1 and None not in signs: C = Cc; eta = signs.pop(); break
assert C is not None
def gsym(k):
    ok = True
    for idx in itertools.combinations(range(11), k):
        M = C
        for a in idx: M = M * gam[a]
        if M.T != M: ok = False; break
    return ok
symmetric_ranks = [k for k in range(6) if gsym(k)]
e = lambda a: [1 if b == a else 0 for b in range(11)]
p1 = [0] * 11; p1[0], p1[1] = 1, I
p2 = [0] * 11; p2[2], p2[3] = 1, I
slash = lambda p: sum((p[a] * gam[a] for a in range(11)), sp.zeros(32))
R = (slash(p1).col_join(slash(p2))).nullspace()
dimR = len(R)
Rm = sp.Matrix.hstack(*R)
x = sp.symbols('x0:%d' % dimR); c = Rm * sp.Matrix(x)
vec = [sp.expand((c.T * C * gam[m] * c)[0]) for m in range(11)]
vec_zero = all(v == 0 for v in vec)
two = {}
for m, nn in itertools.combinations(range(11), 2):
    two[m, nn] = sp.expand((c.T * C * gam[m] * gam[nn] * c)[0])
nonzero = {k: v for k, v in two.items() if v != 0}
biv = {(m, nn): sp.expand(p1[m] * p2[nn] - p1[nn] * p2[m]) for m, nn in itertools.combinations(range(11), 2)}
ref = next(k for k in nonzero if biv[k] != 0)
f = sp.simplify(nonzero[ref] / biv[ref])
prop = all(sp.expand(two[k] - f * biv[k]) == 0 for k in two)
H = sp.hessian(f, x); rank_f = H.rank()

print('f =', f)
Hm = H/2
iso=None
n_=dimR
for i in range(n_):
    if Hm[i,i]==0: iso=[1 if k==i else 0 for k in range(n_)]; break
if iso is None:
    for i in range(n_):
        for j in range(i+1,n_):
            a,b,h=Hm[i,i],Hm[j,j],Hm[i,j]
            disc=sp.nsimplify(h*h-a*b); r=sp.sqrt(disc)
            if r.is_rational or sp.simplify(r**2-disc)==0 and (sp.re(r).is_rational and sp.im(r).is_rational):
                t=(-h+r)/b; iso=[0]*n_; iso[i]=1; iso[j]=t; break
        if iso: break
sol={x[k]:iso[k] for k in range(n_)}
cp = c.subs(sol)
assert sp.simplify(f.subs(sol))==0 and any(v!=0 for v in cp)
A = sp.Matrix.hstack(*[gam[a]*cp for a in range(11)])
ann = 11 - A.rank()
print(dict(eta=eta, symmetric_C_gamma_ranks=symmetric_ranks, dim_R=dimR, vector_bilinear_vanishes=vec_zero,
           two_form_proportional_to_plane_bivector=prop, rank_of_f=rank_f, isotropic_vector=iso, pure_spinor_annihilator_dim=ann))
