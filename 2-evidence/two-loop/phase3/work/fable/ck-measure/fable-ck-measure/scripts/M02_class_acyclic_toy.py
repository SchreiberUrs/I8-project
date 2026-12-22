#!/usr/bin/env python3
"""
M02_class_acyclic_toy.py -- symbolic check (sympy, exact) of Lemma D and of the remark on the
quartet homotopy in REPORT-ck-measure (Sec. 3.4, M4).

Toy non-minimal complex: bosons lam_i, lamb_i (i = 1,2); fermions th_i, r_i.
  Q = q + s,   q = lam_i d/dth_i ,   s = r_i d/dlamb_i .
"eta-class": coefficients rational in (lam, lamb) with poles only on eta = 0, where
  eta = lam^T M(lamb) lam ,  M(lamb) symmetric and quadratic in lamb
(the toy analogue of eta = (lam g_ab lam)(lamb g^ab lamb): bilinear in lam^2 and lamb^2).

Checked:
 D1  xi := (lam^T M th)/eta  has q xi = 1 and Nbar-weight 0.
 D2  rho := s xi is nilpotent and  H := xi (1 - rho + rho^2)  satisfies Q H = 1 exactly.
     => every Q-closed element X of the eta-class is exact inside the class: X = Q(H X).
 D3  Quartet homotopy Kbar := lamb_i d/dr_i :  {s, Kbar} = Nbar (the (lamb,r)-degree), {q, Kbar} = 0.
     For a Q-closed X of Nbar-weight 0:  Q(Kbar X) = 0  -- the homotopy returns no primitive.
 D4  Example: X = s(eta)/eta (weight 0, closed).  Kbar X = 2 (a constant), while X = Q(H X).
 D5  For closed X of weight n != 0:  X = Q(Kbar X)/n, with no new pole.
"""
import sys, json, itertools
import sympy as sp

l1, l2, m1, m2 = sp.symbols('lam1 lam2 lamb1 lamb2')
LAM = [l1, l2]; LAMB = [m1, m2]
# odd generators: th1=0, th2=1, r1=2, r2=3
TH = [0, 1]; R = [2, 3]
a, b, c = 2, 3, 5      # fixed integers defining M

def norm(e):
    return {k: sp.cancel(v) for k, v in e.items() if sp.cancel(v) != 0}
def add(e1, e2, s=1):
    out = dict(e1)
    for k, v in e2.items(): out[k] = out.get(k, 0) + s * v
    return norm(out)
def scal(f, e): return norm({k: f * v for k, v in e.items()})
def mono_mul(k1, k2):
    if set(k1) & set(k2): return None, 0
    lst = list(k1) + list(k2); sign = 1
    for i in range(len(lst)):
        for j in range(i + 1, len(lst)):
            if lst[i] > lst[j]: sign = -sign
    return tuple(sorted(lst)), sign
def mul(e1, e2):
    out = {}
    for k1, v1 in e1.items():
        for k2, v2 in e2.items():
            k, sgn = mono_mul(k1, k2)
            if k is None: continue
            out[k] = out.get(k, 0) + sgn * v1 * v2
    return norm(out)
def gen(i): return {(i,): sp.Integer(1)}
def const(f): return {(): sp.sympify(f)}
def dleft(i, e):                     # left derivative with respect to odd generator i
    out = {}
    for k, v in e.items():
        if i in k:
            pos = k.index(i); sgn = (-1) ** pos
            kk = tuple(x for x in k if x != i)
            out[kk] = out.get(kk, 0) + sgn * v
    return norm(out)
def q(e):
    out = {}
    for i in range(2): out = add(out, scal(LAM[i], dleft(TH[i], e)))
    return out
def s(e):
    out = {}
    for i in range(2):
        de = norm({k: sp.diff(v, LAMB[i]) for k, v in e.items()})
        out = add(out, mul(gen(R[i]), de))
    return out
def Q(e): return add(q(e), s(e))
def Kbar(e):                         # lamb_i d/dr_i
    out = {}
    for i in range(2): out = add(out, scal(LAMB[i], dleft(R[i], e)))
    return out
def Nbar(e):                         # lamb d/dlamb + r d/dr
    out = {}
    for k, v in e.items():
        deg_r = sum(1 for x in k if x in R)
        out[k] = sum(LAMB[i] * sp.diff(v, LAMB[i]) for i in range(2)) + deg_r * v
    return norm(out)
def is_zero(e): return len(norm(e)) == 0
def eq(e1, e2): return is_zero(add(e1, e2, -1))

M = sp.Matrix([[a * m1 ** 2, b * m1 * m2], [b * m1 * m2, c * m2 ** 2]])
lam = sp.Matrix(LAM)
eta = sp.expand((lam.T * M * lam)[0, 0])
vec = (lam.T * M)                      # covector v = lam^T M ;  v.lam = eta
xi = add(scal(vec[0, 0] / eta, gen(TH[0])), scal(vec[0, 1] / eta, gen(TH[1])))

res = {}
res["D1: q xi = 1"] = eq(q(xi), const(1))
res["D1: Nbar xi = 0"] = is_zero(Nbar(xi))
rho = s(xi)
res["D2: rho != 0"] = not is_zero(rho)
rho2 = mul(rho, rho); rho3 = mul(rho2, rho)
res["D2: rho^3 = 0 (nilpotent)"] = is_zero(rho3)
H = mul(xi, add(add(const(1), rho, -1), rho2))
res["D2: Q H = 1"] = eq(Q(H), const(1))
# pole orders of H in eta
def max_pole(e):
    mx = 0
    for v in e.values():
        den = sp.denom(sp.cancel(v))
        k = 0
        while sp.rem(den, eta, l1) == 0 and den != 1 and k < 20:
            den = sp.cancel(den / eta); k += 1
        mx = max(mx, k)
    return mx
res_info = {"max eta-pole order of xi": max_pole(xi), "max eta-pole order of H": max_pole(H)}

# D3
tests = [mul(gen(R[0]), scal(m2 / eta * l1 ** 2, gen(TH[1]))),
         scal(m1 * m2 * l1 * l2 / eta, const(1)),
         mul(gen(R[0]), gen(R[1])),
         scal(m1 ** 3 * l2, gen(R[1]))]
res["D3: {s,Kbar} = Nbar on test elements"] = all(eq(add(s(Kbar(t)), Kbar(s(t))), Nbar(t)) for t in tests)
res["D3: {q,Kbar} = 0 on test elements (both odd)"] = all(is_zero(add(q(Kbar(t)), Kbar(q(t)))) for t in tests + [xi, H])
# a closed weight-0 element with eta-poles: X = Q(f), f of weight 0
f = scal(m1 * m2 * l2 ** 2 / eta, gen(TH[0]))
X = Q(f)
res["D3: X = Q(f) is closed, weight 0, nonzero"] = is_zero(Q(X)) and is_zero(Nbar(X)) and not is_zero(X)
res["D3: Q(Kbar X) = 0  (quartet homotopy gives no primitive at weight 0)"] = is_zero(Q(Kbar(X)))
res["D3: but X = Q(H X)"] = eq(Q(mul(H, X)), X)
# D4: dlog class
Xlog = scal(1 / eta, s(const(eta)))
res["D4: X = s(eta)/eta closed, weight 0"] = is_zero(Q(Xlog)) and is_zero(Nbar(Xlog))
res["D4: Kbar X = 2 (constant; no primitive)"] = eq(Kbar(Xlog), const(2))
res["D4: X = Q(H X)"] = eq(Q(mul(H, Xlog)), Xlog)
# D5: weight n != 0
g = scal(m1 ** 2 * m2 * l1 / eta, gen(TH[1]))         # weight 3 - 2 = 1
Y = Q(g)
n = 1
res["D5: weight-1 closed Y: Nbar Y = Y"] = eq(Nbar(Y), Y)
res["D5: Y = Q(Kbar Y)/n"] = eq(Q(Kbar(Y)), scal(n, Y))
res_info["max eta-pole order of Y"] = max_pole(Y)
res_info["max eta-pole order of Kbar Y"] = max_pole(Kbar(Y))

ok = all(res.values())
for k, v in res.items(): print(("PASS " if v else "FAIL ") + k)
for k, v in res_info.items(): print("INFO", k, "=", v)
print("ALL PASS" if ok else "SOME FAIL")
if len(sys.argv) > 1:
    json.dump({"results": res, "info": res_info, "all_pass": ok}, open(sys.argv[1], "w"), indent=1)
sys.exit(0 if ok else 1)
