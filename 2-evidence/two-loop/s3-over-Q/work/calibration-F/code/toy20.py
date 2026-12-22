"""Control: purely holomorphic theta(1,2,2) on C^2 (d = 2, r = 0).  Two odd directions per vertex, as on C x R.
Extended edge form  Omega = c^2 exp(-Dz1 u1 - Dz2 u2) du1 ^ du2 = K + dT ^ p,  c = 1/(2 pi i),  u_i = Dzb_i/(2T):
    K = c^2 E (dDzb1 ^ dDzb2)/(4 T^2),   p = c^2 E (Dzb2 dDzb1 - Dzb1 dDzb2)/(4 T^3).
Vertex trace: coefficient of theta1_v theta2_v, measure (dzb1^dz1)(dzb2^dz2); tree edge = +1.
Gaussian: zb^i -> A^-1 k^i, factor ((2 pi i)^3/det A)^2.
Separated form:  S = (2 pi i)^-4 (dyA1 ^ dyB1) ^ (dyA2 ^ dyB2),  y^i = saddle currents of direction i on a1, b1.
Question: f_m = eps * S_m ; the Koszul count for two odd directions per vertex predicts eps = (-1)^C(2,2) = -1.
"""
import sympy as sp, random, json
from engine import GA, Graph

random.seed(2611)
g = Graph(4, [(0, 3), (0, 1), (1, 3), (0, 2), (2, 3)], {})
T = g.T
z1 = [None] + [sp.Symbol(f"p{v}") for v in range(1, 4)]      # zb^1_v
z2 = [None] + [sp.Symbol(f"q{v}") for v in range(1, 4)]      # zb^2_v
def th(i, v):                                                # generators: theta^1_v -> 2(v-1), theta^2_v -> 2(v-1)+1
    return GA() if v == 0 else GA.gen(2 * (v - 1) + i)
def pos(arr, v):
    return sp.Integer(0) if v == 0 else arr[v]
def Kf(e):
    a, b = g.edges[e]
    return (th(0, a) - th(0, b)) * (th(1, a) - th(1, b))
def pf(e):
    a, b = g.edges[e]
    d1 = th(0, a) - th(0, b); d2 = th(1, a) - th(1, b)
    D1 = pos(z1, a) - pos(z1, b); D2 = pos(z2, a) - pos(z2, b)
    return d1.scale(D2) - d2.scale(D1)
kB1, kC1, kB2, kC2 = sp.symbols("kB1 kC1 kB2 kC2")
Am = g.laplacian()
zeta1 = Am.LUsolve(sp.Matrix([kB1, kC1, 0])); zeta2 = Am.LUsolve(sp.Matrix([kB2, kC2, 0]))
def currents(zeta):
    zb = {0: sp.Integer(0), 1: zeta[0], 2: zeta[1], 3: zeta[2]}
    return [(zb[a] - zb[b]) / (2 * T[e]) for e, (a, b) in enumerate(g.edges)]
u1 = currents(zeta1); u2 = currents(zeta2)
grads = [[sp.diff(u[j], T[i]) for i in range(5)] for u in (u1, u2) for j in (0, 1)]   # dyA1, dyB1, dyA2, dyB2
def wsign(idx):
    inv = sum(1 for i in range(len(idx)) for j in range(i + 1, len(idx)) if idx[i] > idx[j])
    return -1 if inv % 2 else 1
Qs = []
for m in range(5):
    prod = GA.scal(1)
    for e in range(5):
        prod = prod * (Kf(e) if e == m else pf(e))
    Qs.append(prod.coeff(tuple(range(6))))
res = []
for trial in range(6):
    sub = {T[i]: sp.Rational(random.randint(1, 30), random.randint(1, 30)) for i in range(5)}
    sub.update({kB1: sp.Rational(2, 3), kC1: sp.Rational(-5, 7), kB2: sp.Rational(3, 5), kC2: sp.Rational(4, 9)})
    Tv = [sub[t] for t in T]
    detA = sp.Rational(Am.subs(sub).det())
    zs = {z1[v]: sp.Rational(zeta1[v - 1].subs(sub)) for v in range(1, 4)}
    zs.update({z2[v]: sp.Rational(zeta2[v - 1].subs(sub)) for v in range(1, 4)})
    gv = [[sp.Rational(x.subs(sub)) for x in row] for row in grads]
    def two(ga, gb):
        return {(i, j): ga[i] * gb[j] - ga[j] * gb[i] for i in range(5) for j in range(i + 1, 5) if ga[i] * gb[j] - ga[j] * gb[i] != 0}
    r1 = two(gv[0], gv[1]); r2 = two(gv[2], gv[3])
    row = []
    for m in range(5):
        mono = tuple(i for i in range(5) if i != m)
        Sm = sum(wsign(a + b) * ca * cb for a, ca in r1.items() for b, cb in r2.items() if not set(a) & set(b) and tuple(sorted(a + b)) == mono)
        # f_m * (2 pi i)^4 :  c^10 (2 pi i)^6 = (2 pi i)^-4 ; T powers: K 1/(4 T_m^2), p 1/(4 T^3) ; 1/detA^2
        fm = sp.Rational(1, 4 ** 5) * Tv[m] ** -2 * sp.prod([Tv[e] ** -3 for e in range(5) if e != m]) / detA ** 2 * sp.Rational(Qs[m].subs(zs))
        row.append(sp.Rational(fm / Sm))
    res.append([str(x) for x in row])
    print(trial, "f_m/S_m:", [str(x) for x in row])
flat = sorted(set(x for r in res for x in r))
print("eps in", flat, " (Koszul prediction for two odd directions per vertex: -1)")
json.dump({"f_over_S": res, "eps": flat}, open("../toy20.json", "w"), indent=1)
