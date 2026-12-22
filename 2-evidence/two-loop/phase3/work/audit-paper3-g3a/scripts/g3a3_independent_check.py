#!/usr/bin/env python3
"""G3a.3/G3a.4 independent checks (auditor, audit-paper3-g3a). Written from scratch;
imports nothing from work/six-particle-check. Exact arithmetic (fractions, sympy).

K  kinematics of the fixture from the spinors (conservation, brackets, masses, A, T, O1, O2, Haf)
P  polynomial identities in general massless six-point kinematics (mod momentum conservation):
   P1 2A-T = 6 Haf(s);  P2 sum over 60 unoriented hexagons of int_{Delta5} X^3 = (3A+T)/60480
   = O1/6048 - O2/967680;  P3 double-soft (p5=p6=0) reduction to stu/2016;  P4 three boxes = stu/2016
C  four-point calibrations (Virasoro-Shapiro tree, E_{3/2}, E_(0,1), KK box, circle table, 3/10)
G  Green-Wen 1904.13394 eqs (3.28)-(3.33): d_g from the lowering equation; d3/d2 = -pi^2/105
E  six-particle reads from the stated O1/O2 coefficients; residuals; normalization-free combination
R  the follow-up's Spin(7) row algebra (given rows): dual certificate, S-row identity, b_Z, D_Z(g)
F  flavour selection rule on all 15 two-particle and 10 three-particle channels (256 states each)
"""
import json, sys, itertools
from fractions import Fraction as Fr
import sympy as sp

res = {}
def chk(name, cond, detail=None):
    if not cond:
        raise AssertionError(name)
    res[name] = detail if detail is not None else True

# ---------------- K: kinematics ----------------
lam = [(3,0),(0,3),(3,9),(-1,-8),(-4,-5),(-1,1)]
eps = [1,1,1,-1,-1,-1]
lt = [(e*a, e*b) for e,(a,b) in zip(eps, lam)]
def ang(i,j): return lam[i][0]*lam[j][1]-lam[i][1]*lam[j][0]
def sq(i,j):  return lt[i][0]*lt[j][1]-lt[i][1]*lt[j][0]
P = [[sum(lam[i][a]*lt[i][b] for i in range(6)) for b in range(2)] for a in range(2)]
chk('K.conservation', P == [[0,0],[0,0]])
s = {(i,j): ang(i,j)*sq(i,j) for i in range(6) for j in range(i+1,6)}
def sI(I):
    I = sorted(I); return sum(s[(a,b)] for a,b in itertools.combinations(I,2))
pairs = list(itertools.combinations(range(6),2))
triples = list(itertools.combinations(range(6),3))
A = sum(s[p]**3 for p in pairs)
T = sum(sI(t)**3 for t in triples)
O1 = Fr(10*A+3*T, 32); O2 = 2*A - T
matchings = []
def pm(rest):
    if not rest: yield []; return
    a = rest[0]
    for b in rest[1:]:
        r = [x for x in rest if x not in (a,b)]
        for m in pm(r): yield [(a,b)]+m
matchings = list(pm(list(range(6))))
Haf = sum(s[m[0]]*s[m[1]]*s[m[2]] for m in matchings)
h = ang(0,1)**4 * sq(2,3)**4
chk('K.values', (ang(0,1),sq(2,3),h,Haf,O1,O2) == (9,15,332150625,-47781576,Fr(525096513,2),-286689456),
    {'<12>':9,'[34]':15,'h':h,'Haf':Haf,'O1':str(O1),'O2':O2,'A':A,'T':T,'15 matchings':len(matchings)})
chk('K.masses', [s[p] for p in pairs] == [81,729,-576,-225,-9,81,-9,-144,-9,-225,-441,-144,729,81,81]
    and [sI(t) for t in triples if 0 in t] == [891,-504,-288,63,-72,63,576,-72,-504,-153]
    and all(sI(t) != 0 for t in triples) and all(v != 0 for v in s.values()))
chk('K.O2=6Haf', O2 == 6*Haf)
# three-plane: p_i symmetric 2x2 -> momenta span <= 3 dims
chk('K.three-plane', all(lam[i][0]*lt[i][1] == lam[i][1]*lt[i][0] for i in range(6)))

# ---------------- P: polynomial identities (exact, integer arithmetic) ----------------
# A homogeneous cubic in the 9 free invariants vanishes identically iff it vanishes on the
# 165 lattice points x in N^9 with |x| = 3 (principal lattice of the simplex |x|=3).
from math import factorial
FREE = [(0,1),(0,2),(0,3),(0,4),(1,2),(1,3),(1,4),(2,3),(2,4)]
def kin(xv):
    v = dict(zip(FREE, xv))
    v[(3,4)] = -(sum(xv))
    for i in range(5):
        v[(i,5)] = -sum(v[tuple(sorted((i,j)))] for j in range(5) if j != i)
    assert all(sum(v[tuple(sorted((i,j)))] for j in range(6) if j != i) == 0 for i in range(6))
    return v
def sI_v(v, I):
    I = sorted(I); return sum(v[(a,b)] for a,b in itertools.combinations(I,2))
lattice = [xv for xv in itertools.product(range(4), repeat=9) if sum(xv) == 3]
chk('P.lattice', len(lattice) == 165)
orders = set()
for perm in itertools.permutations(range(1,6)):
    o = (0,)+perm; rev = (0,)+tuple(reversed(perm)); orders.add(min(o, rev))
orders = sorted(orders)
chk('P.orders', len(orders) == 60)
F11 = factorial(11)
def weights(order):
    terms = []
    for a in range(6):
        for b in range(a+1,6):
            L = [order[k] for k in range(a+1,b+1)]
            if len(L) in (1,5): continue
            terms.append(((a,b), tuple(L)))
    W = []
    for (t1,l1),(t2,l2),(t3,l3) in itertools.product(terms, repeat=3):
        nu = [0]*6
        for x_ in t1+t2+t3: nu[x_] += 1
        num = 1
        for k in nu: num *= factorial(k)
        W.append((F11//factorial(11)*num, l1, l2, l3))   # integral = num/11!
    return W
ALLW = [weights(o) for o in orders]
def M_times_11fact(v):
    cache = {}
    def sv(L):
        if L not in cache: cache[L] = sI_v(v, L)
        return cache[L]
    return sum(w*sv(a)*sv(b)*sv(c) for W in ALLW for (w,a,b,c) in W)
ok1 = ok2 = True
for xv in lattice:
    v = kin(xv)
    Av = sum(v[p]**3 for p in pairs); Tv = sum(sI_v(v,t)**3 for t in triples)
    Hv = sum(v[m[0]]*v[m[1]]*v[m[2]] for m in matchings)
    ok1 &= (2*Av - Tv == 6*Hv)
    ok2 &= (Fr(M_times_11fact(v), F11) == Fr(3*Av+Tv, 60480))
chk('P1.2A-T=6Haf (general kinematics)', ok1)
chk('P2.hexagon moment (general kinematics)', ok2)
# identity in the GW basis
chk('P2.GW basis', all(Fr(10*a+3*t,32*6048) - Fr(2*a-t,967680) == Fr(3*a+t,60480) for a,t in ((1,0),(0,1))))
# at the fixture
vf = {p: s[p] for p in pairs}
Mfix = Fr(M_times_11fact(vf), F11)
chk('P2.M at fixture', Mfix == Fr(6118983,140) == Fr(3*A+T,60480), {'M': str(Mfix)})
# P3 double soft: p5=p6=0, 4-point kinematics (s,t,u) on legs 1..4; a binary cubic is fixed by 4 ratios
ok3 = True
for (s4,t4) in ((1,2),(3,-1),(2,5),(-4,7)):
    u4 = -s4-t4
    v = {p: 0 for p in pairs}
    v[(0,1)] = v[(2,3)] = s4; v[(0,3)] = v[(1,2)] = t4; v[(0,2)] = v[(1,3)] = u4
    ok3 &= (Fr(M_times_11fact(v), F11) == Fr(s4*t4*u4, 2016))
chk('P3.double-soft -> stu/2016', ok3)
# P4 three boxes: int over Delta3 (u1 u3 s + u2 u4 t)^3 summed over three orders
def boxint(a,b):
    tot = Fr(0)
    for k in range(4):
        # (u1u3 a)^(3-k) (u2u4 b)^k * C(3,k)
        nu = [3-k, k, 3-k, k]
        num = 1
        for m in nu: num *= factorial(m)
        tot += Fr(factorial(3), factorial(k)*factorial(3-k)) * a**(3-k) * b**k * Fr(num, factorial(9))
    return tot
ok4 = True
for (s4,t4) in ((1,2),(3,-1),(2,5),(-4,7)):
    u4 = -s4-t4
    ok4 &= (boxint(s4,t4)+boxint(t4,u4)+boxint(u4,s4) == Fr(s4*t4*u4,2016))
chk('P4.three boxes = stu/2016', ok4)

# ---------------- C: four-point calibrations ----------------
pi, z3 = sp.pi, sp.zeta(3)
lP, R = sp.symbols('lP R', positive=True)
lam11 = pi**2/96
z2, z4, z6 = pi**2/6, pi**4/90, pi**6/945
eta = lP**3/(4*R); q = (R/lP)**3            # alpha'=lP^3/R, g_s^2=(R/lP)^3
# E_(0,1) perturbative coefficients times 3 (amplitude normalisation in which the R^4 tree is 2 zeta3)
E01 = {0: sp.Rational(2,3)*z3**2, 1: sp.Rational(4,3)*z2*z3, 2: sp.Rational(8,5)*z2**2, 3: sp.Rational(4,27)*z6}
# Virasoro-Shapiro: tree D6R4 coefficient (stu units) = 2 zeta3^2 = 3 * (2/3) zeta3^2
xx = sp.symbols('xx'); ss, tt = sp.symbols('ss tt'); uu = -ss-tt
lg = sp.series(sp.loggamma(1-xx)-sp.loggamma(1+xx), xx, 0, 8).removeO()
expo = sp.expand(sum(lg.subs(xx, v) for v in (ss,tt,uu)))
c3s = sp.Poly(expo, ss, tt)
# exp(expo) through degree 6; expo has only odd degrees 3,5,7
e3 = sum(c*ss**m[0]*tt**m[1] for m,c in c3s.terms() if sum(m)==3)
deg6 = sp.expand(e3**2/2)
chk('C.VS tree', sp.simplify(e3 - 2*z3*ss*tt*uu) == 0 and sp.simplify(deg6 - 2*z3**2*(ss*tt*uu)**2) == 0)
cg_string = {g: 3*E01[g]/4**6 for g in range(4)}    # stripped h c_g units
chk('C.c2', sp.simplify(cg_string[2] - pi**4/30720) == 0 and sp.simplify(sp.Rational(3,10)*lam11**2 - pi**4/30720) == 0)
chk('C.c3', sp.simplify(cg_string[3] - pi**6/8709120) == 0)
chk('C.c1', sp.simplify(cg_string[1] - 4*z2*z3/4**6) == 0)
# circle table (11d units)
tab = {'V60': 2*z3*eta**3, 'V61': 4*z2*eta**3*q, 'V102': sp.Rational(4,3)*z4*eta**5*q**2,
       'V123': sp.Rational(4,9)*z6*eta**6*q**3, 'V122': sp.Rational(24,5)*z2**2*eta**6*q**2}
want = {'V60': z3*lP**9/(32*R**3), 'V61': pi**2*lP**6/96, 'V102': pi**4*lP**9*R/69120,
        'V123': pi**6*lP**9*R**3/8709120, 'V122': pi**4*lP**12/30720}
chk('C.table', all(sp.simplify(tab[k]-want[k]) == 0 for k in tab))
chk('C.ratios', sp.simplify(want['V122']/want['V61']**2 - sp.Rational(3,10)) == 0 and
    sp.simplify(eta*want['V102']/want['V61']**2 - sp.Rational(1,30)) == 0 and
    sp.simplify(eta**3*want['V123']/want['V61']**3 - sp.Rational(1,630)) == 0)
# KK box: kappa^2/(2 pi R (4pi)^5) with 2kappa^2=(2pi)^8 lP^9
k2 = (2*pi)**8*lP**9/2
pref = sp.simplify(k2/(2*pi*R*(4*pi)**5))
U6 = pref*(z3/pi**2)/R**2*sp.Rational(1,2)
U12 = pref*1*2*R**4*z4*sp.Rational(1,6)*sp.Rational(1,2016)
chk('C.KK', sp.simplify(pref - pi**2*lP**9/(16*R)) == 0 and sp.simplify(U6 - want['V60']) == 0
    and sp.simplify(U12 - want['V123']) == 0)
# genus-one/tree ratio and Gamma expansion of zeta functional: 2Gamma(-1)zeta(-2) limit -> zeta(3)/pi^2
# zeta continuation: 2 Gamma(-1+e) zeta(-2+2e) -> -4 zeta'(-2) = zeta(3)/pi^2 (zeta'(-2) = -zeta(3)/(4 pi^2));
# checked numerically at 60 digits (only numerical check in this script)
import mpmath as mpm
mpm.mp.dps = 60
e0 = mpm.mpf('1e-30')
lim = 2*mpm.gamma(-1+e0)*mpm.zeta(-2+2*e0)
chk('C.zeta-continuation (numerical, 60 digits)', abs(lim - mpm.zeta(3)/mpm.pi**2) < mpm.mpf('1e-25') and
    abs(mpm.zeta(-2, derivative=1) + mpm.zeta(3)/(4*mpm.pi**2)) < mpm.mpf('1e-50'))

# ---------------- G: Green-Wen d_g ----------------
x_ = sp.symbols('x_')
E1 = {3: 2*z3**2, 1: sp.Rational(4,3)*z2*z3, -1: -sp.Rational(8,5)*z2**2, -3: -sp.Rational(4,9)*z6}   # GW (3.28)
E0E1 = {3: 4*z3**2, 1: sp.Rational(16,3)*z2*z3, -1: -sp.Rational(16,3)*z2**2}                          # GW (3.29)
# (3.28) equals 2 D E_(0,1) with D_0 y^x = (x/2) y^x
chk('G.E1=2DE0', all(sp.simplify(E1[k] - k*E01[g]) == 0 for k,g in ((3,0),(1,1),(-1,2),(-3,3))))
# (3.29) from E_{3/2} = 2z3 y^{3/2} + 4 z2 y^{-1/2}, E_1(3/2) = 2 D E_{3/2}: same ratios up to overall factor
E32 = {sp.Rational(3,2): 2*z3, -sp.Rational(1,2): 4*z2}
E132 = {k: k*v for k,v in E32.items()}
prod = {}
for a,va in E32.items():
    for b,vb in E132.items():
        prod[a+b] = prod.get(a+b,0)+va*vb
ratio = sp.simplify(E0E1[3]/prod[3])
chk('G.(3.29) shape', all(sp.simplify(E0E1[k]-ratio*prod[k]) == 0 for k in (3,1,-1)), {'overall factor vs naive': str(ratio)})
rhs = {k: E1.get(k,0) - sp.Rational(1,2)*E0E1.get(k,0) for k in (3,1,-1,-3)}
chk('G.tree cancels', sp.simplify(rhs[3]) == 0)
E22 = {k: sp.simplify(rhs[k]/(sp.Rational(k-2,2))) for k in (1,-1,-3)}
norm = E22[1]/(z2*z3)
d = {1: sp.simplify(E22[1]/norm), 2: sp.simplify(E22[-1]/norm), 3: sp.simplify(E22[-3]/norm)}
chk('G.(3.33)', sp.simplify(d[1]-z2*z3) == 0 and sp.simplify(d[2]+sp.Rational(4,15)*z2**2) == 0
    and sp.simplify(d[3]-z6/15) == 0 and sp.simplify(d[2]+pi**4/135) == 0 and sp.simplify(d[3]-pi**6/14175) == 0
    and sp.simplify(d[3]/d[2] + pi**2/105) == 0, {g: str(v) for g,v in d.items()})

# ---------------- E: six-particle reads ----------------
c2, c3 = pi**4/30720, pi**6/8709120
def Dfun(a,b): return b + Fr(5,32)*a
coef = {'B2': (Fr(20,3), Fr(-1,24)), 'P2': (Fr(20,3), Fr(-7,192)),
        'B3': (Fr(4), Fr(-1,40)),   'P3': (Fr(4), Fr(-5,128))}
# soft descendant a = x(x+1)/3 with x = 4 (g=2), 3 (g=3)
chk('E.descendant', coef['B2'][0] == Fr(4*5,3) and coef['B3'][0] == Fr(3*4,3))
# D functional kills T = 4 O1 - 5 O2/8
chk('E.D(T)=0', Dfun(4, Fr(-5,8)) == 0 and Fr(10*A+3*T,32) == O1 and 4*O1 - Fr(5,8)*O2 == T)
# B2 from D=1 (released 3/10 row): b = 1 - 5/32*20/3
chk('E.B2 from D=1', Dfun(*coef['B2']) == 1)
# B2 via NMHV singlet sewing route: N_sphere=(423/2)O1-(99/64)O2, N_R4R4 = -9T/32 per unit lambda^2/c, move 2 -> 10/3, times 2/63
Ns = (Fr(423,2), Fr(-99,64)); Npole = (Fr(-9,32)*4, Fr(-9,32)*Fr(-5,8))
Ncl = tuple(a + (Fr(10,3)-2)*b for a,b in zip(Ns, Npole))
chk('E.B2 second route', tuple(Fr(2,63)*v for v in Ncl) == coef['B2'] and
    (Fr(24*4,1)+Fr(33,4)*14, Fr(33,4)*Fr(-3,16)) == Ns)
# P_g from the stated IIB row identity
def DS_iib(g, DZ=None):
    rS = Fr(6-g,2); rZ = Fr(3-2*g,2); xZ = 3-2*g
    if DZ is None: DZ = Fr(5,32)*Fr(xZ*(xZ+1),3)
    return Fr(5,16)*2 + Fr(13,48)*rS + Fr(31,96)*rZ + Fr(1,8)*DZ
chk('E.P from rows', Dfun(*coef['P2']) == DS_iib(2) == Fr(193,192) and Dfun(*coef['P3']) == DS_iib(3) == Fr(75,128)
    and DS_iib(0) == 2, {'D_P2': '193/192', 'D_P3': '75/128', 'D_B3': str(Dfun(*coef['B3']))})
amp = {k: (c2 if k[-1]=='2' else c3)*h*(a*O1 + b*O2) for k,(a,b) in coef.items()}
amp = {k: sp.nsimplify(v) for k,v in amp.items()}
want_amp = {'B2': sp.Rational(1219454416688625,64)*pi**4, 'B3': sp.Rational(9032995679175,224)*pi**6,
            'P2': sp.Rational(155957909666711625,8192)*pi**4, 'P3': sp.Rational(2321263938497625,57344)*pi**6}
chk('E.reads', all(sp.simplify(amp[k]-want_amp[k]) == 0 for k in amp))
d2 = sp.simplify(amp['B2']-amp['P2']); d3 = sp.simplify(amp['B3']-amp['P3'])
chk('E.residuals', sp.simplify(d2 - sp.Rational(132255669432375,8192)*pi**4) == 0 and
    sp.simplify(d3 + sp.Rational(8817044628825,57344)*pi**6) == 0 and
    sp.simplify(d2 + h*c2*O2/192) == 0 and sp.simplify(d3 - 9*h*c3*O2/640) == 0)
chk('E.combination', sp.simplify(105*d3 + pi**2*d2) == 0 and 57344 == 7*8192 and 15*8817044628825 == 132255669432375)
NS2 = sp.simplify(d2/(d[2]*h*O2)); NS3 = sp.simplify(d3/(d[3]*h*O2))
chk('E.normalization', NS2 == NS3 == sp.Rational(3,131072) and 8*NS2 == sp.Rational(3,16384), {'NS': str(NS2), 'ZZ': str(8*NS2)})
# normalization-free: for ANY common K, residuals K*d_g*hO2 satisfy the combination
K = sp.Symbol('K')
chk('E.K-independence', sp.simplify(105*K*d[3] + pi**2*K*d[2]) == 0)

# ---------------- R: follow-up row algebra (rows as stated in FOLLOWUP table) ----------------
M = sp.Matrix
rows = {'MHV': M([[0,0,0,0,0,64,-256]]), '70S': M([[0,0,0,0,0,96,0]]), '70Z': M([[0,0,-48,0,0,48,384]]),
        'P1': M([[0,4,-4,-4,4,0,0]]), 'P2': M([[4,0,8,0,-4,-12,0]]), 'P3': M([[0,16,16,16,16,0,256]]),
        'XX': M([[0,0,0,16,16,0,0]]), 'ZZ': M([[2,-56,0,0,70,14,224]]), 'm35': M([[0,0,0,1,-1,0,0]]),
        'S': M([[0,0,0,16,16,64,256]])}
cert = [sp.Rational(11,2), sp.Rational(-29,6), sp.Rational(11,4), -23, sp.Rational(1,2), sp.Rational(9,4), -128]
comb = sum((c*rows[k] for c,k in zip(cert, ['MHV','70S','70Z','P1','P2','P3','m35'])), sp.zeros(1,7))
chk('R.dual certificate', comb == rows['ZZ'])
g_ = sp.Symbol('g')
DZ_formula = sp.expand(cert[0]*2 + cert[1]*(6-g_)/2 + cert[2]*(3-2*g_)/2)
chk('R.DZ(g)', sp.simplify(DZ_formula - (sp.Rational(5,8) - g_/3)) == 0)
# S-row identity: S = 5/16 MHV + 13/48 70S + 31/96 70Z + 1/8 ZZ + (-9/8) P1 + (-1/16) P2 + (23/32) P3
Sc = (sp.Rational(5,16)*rows['MHV'] + sp.Rational(13,48)*rows['70S'] + sp.Rational(31,96)*rows['70Z']
      + sp.Rational(1,8)*rows['ZZ'] - sp.Rational(9,8)*rows['P1'] - sp.Rational(1,16)*rows['P2'] + sp.Rational(23,32)*rows['P3'])
chk('R.S-row identity', Sc == rows['S'])
# solve genus one with D_X = 1/6 and with m35 = 0
Mat = sp.Matrix.vstack(rows['MHV'], rows['70S'], rows['70Z'], rows['P1'], rows['P2'], rows['P3'], rows['XX'])
chk('R.invertible', Mat.det() != 0)
def solve_g(g, last_row, last_val):
    Mg = sp.Matrix.vstack(*[rows[k] for k in ['MHV','70S','70Z','P1','P2','P3']], last_row)
    rhs_ = sp.Matrix([2, sp.Rational(6-g,2), sp.Rational(3-2*g,2), 0, 0, 0, last_val])
    v = Mg.solve(rhs_)
    return (rows['ZZ']*v)[0]
DZ1a = solve_g(1, rows['XX'], sp.Rational(1,6)); DZ1b = solve_g(1, rows['m35'], 0); DZ2 = solve_g(2, rows['m35'], 0); DZ0 = solve_g(0, rows['m35'], 0)
aZ = lambda g: sp.Rational((3-2*g)*(4-2*g),3)
bZ = {g: DZ - sp.Rational(5,32)*aZ(g) for g,DZ in ((0,DZ0),(1,DZ1a),(2,DZ2))}
chk('R.b_Z', DZ1a == DZ1b == sp.Rational(7,24) and bZ[1] == sp.Rational(3,16) and bZ[2] == sp.Rational(-1,24) and bZ[0] == 0,
    {'b_Z(0,1,2)': [str(bZ[g]) for g in (0,1,2)]})
N1 = sp.simplify(cg_string[1]*bZ[1]/d[1]); N2 = sp.simplify(cg_string[2]*bZ[2]/d[2])
chk('R.N independent of 11d', N1 == N2 == sp.Rational(3,16384))
# genus two directly: D_S(IIB, g=2) with b_Z(2) equals D_B2 = 1, no d_g needed
chk('R.genus-two direct', DS_iib(2, DZ=Fr(-1,24)) == 1)
# genus three: required b_Z(3) and the value m35=0 would give
bZ3_req = sp.simplify(sp.Rational(3,16384)*d[3]/cg_string[3])
chk('R.genus-three', bZ3_req == sp.Rational(9,80) and DS_iib(3, DZ=Fr(5,32)*2 + Fr(9,80)) == Fr(3,5),
    {'b_Z(3) required': '9/80', 'b_Z(3) if m35 were 0': str(sp.Rational(5,8)-1-sp.Rational(5,16))})
# XX torus value
chk('R.XX', sp.Rational(2,3)*sp.Rational(5,32) + sp.Rational(1,16) == sp.Rational(1,6) and
    sp.expand(sp.Rational(32,16)*1) == 2)

# ---------------- F: flavour selection rule ----------------
legs = [[1]*8,[1]*8,[0]*8,[0]*8,[1,1,1,1,0,0,0,0],[1,1,1,1,0,0,0,0]]
tot = [sum(l[f] for l in legs) for f in range(8)]
chk('F.occupations', tot == [4,4,4,4,2,2,2,2])
def allowed(n, occ):
    lo, hi = min(occ), max(occ)
    if n == 3: return lo == hi and lo in (1,2)
    if n == 4: return lo == hi == 2
    if n == 5: return hi - lo <= 1 and lo >= 2 and hi <= 3
    raise ValueError
bad = []
nchan = 0
for k in (2,3):
    for I in itertools.combinations(range(6), k):
        if k == 3 and 0 not in I: continue
        nchan += 1
        J = [i for i in range(6) if i not in I]
        for v in itertools.product((0,1), repeat=8):
            occI = [sum(legs[i][f] for i in I) + v[f] for f in range(8)]
            occJ = [sum(legs[j][f] for j in J) + 1 - v[f] for f in range(8)]
            if allowed(len(I)+1, occI) and allowed(len(J)+1, occJ):
                bad.append((I, v))
chk('F.no residue', nchan == 25 and not bad, {'channels': nchan, 'states per channel': 256})

out = {'script': 'g3a3_independent_check.py', 'sympy': sp.__version__, 'all_pass': True,
       'results': {k: (v if isinstance(v,(bool,dict,list,str,int)) else str(v)) for k,v in res.items()}}
txt = json.dumps(out, indent=1, sort_keys=True, default=str)
print(txt)
if '--out' in sys.argv:
    open(sys.argv[sys.argv.index('--out')+1], 'w').write(txt+'\n')
