"""C2.1 (track C): exact weight bookkeeping for the E_c apex shell term of CK Ward words.

Apex scaling S'': lambda, lambdabar -> s, r -> s^2, theta, x, momenta fixed (w = d/dlambda -> s^-1,
wbar = d/dlambdabar -> s^-1, s_r = d/dr -> s^-2).  Under S'' the nonminimal variable X = lambda.lambdabar
+ r.theta has weight 2 and Q = lambda d_theta + (lambda gamma theta) k + r wbar has weight +1.
For a monomial with counts (lam, lbar, r, w, wbar, sr):
   S''-weight  D  = lam + lbar + 2 r - w - wbar - 2 sr
   ghost       gh = lam - lbar - w + wbar          (r, sr, theta, D_alpha, d_x have ghost 0)
   D - gh = 2 (beta + rho),  beta = lbar - wbar,  rho = r - sr.
Factor contents are read off Karlsson arXiv:1412.5983 v3 eq. (4.4a-c) (b, R, T), with
eta = (lambda gamma^ab lambda)(lambdabar gamma_ab lambdabar), L^(p) = (lbar g lbar)(lbar g r)^p,
N = lambda w, Nbar = lambdabar wbar, and the CK loop regulator k((lambda D)S + (lambda g_ab D)S^ab - N Nbar - N_ab Nbar^ab)
(S = lambdabar s, S^ab = lambdabar gamma^ab s, s conjugate to r: this is forced by ghost(chi) = -1 for
chi = -k(N S + N_ab S^ab); CK 1212.5175 sec. 3).  Nonminimal measures (11D analogues of Berkovits-Nekrasov; Karlsson: [dr] ~ lbar^7 d_r^23):
[dlambda] ~ lambda^-7 d^23 lambda, [dlambdabar] ~ lbar^-7 d^23 lbar, [dr] ~ lbar^7 d_r^23.
Pure counting with exact integers; no loop integral and no CK coefficient is evaluated.
"""
import json
from collections import Counter

KEYS = ('lam', 'lbar', 'r', 'w', 'wbar', 'sr')


def mono(**kw):
    c = Counter({k: 0 for k in KEYS})
    c.update(kw)
    return c


def add(*ms):
    c = Counter({k: 0 for k in KEYS})
    for m in ms:
        for k in KEYS:
            c[k] += m[k]
    return c


def scale(m, n):
    return Counter({k: n * m[k] for k in KEYS})


def D(m):
    return m['lam'] + m['lbar'] + 2 * m['r'] - m['w'] - m['wbar'] - 2 * m['sr']


def gh(m):
    return m['lam'] - m['lbar'] - m['w'] + m['wbar']


def betarho(m):
    return (m['lbar'] - m['wbar']) + (m['r'] - m['sr'])


# elementary factors
ETA = mono(lam=2, lbar=2)
LBL = mono(lbar=2)                  # (lambdabar gamma_ab lambdabar)
LBR = mono(lbar=1, r=1)             # (lambdabar gamma_ab r)  /  (lambdabar r)
RR = mono(r=2)                      # (r r)
LL = mono(lam=2)                    # (lambda gamma^(k) lambda)
LD = mono(lam=1)                    # (lambda gamma D): D_alpha weight 0, ghost 0
N = mono(lam=1, w=1)                # N = lambda w
NBAR = mono(lbar=1, wbar=1)
DX = mono()                         # d_i, D_alpha
LAMBDA = mono(lam=1)
LBAR = mono(lbar=1)
R_ = mono(r=1)
S_ = mono(lbar=1, sr=1)            # S = lambdabar s (ghost -1)
RS = mono(r=1, sr=1)                # (r s)


def L(p):
    return add(LBL, scale(LBR, p))


def inv(m, k=1):
    return scale(m, -k)


TERMS = {
    # b-ghost (4.4a)
    'b0: eta^-1 (lb g lb)(l g g D) d': add(inv(ETA), LBL, LD, DX),
    'b1a: eta^-2 L1 (l g D)(l g D)': add(inv(ETA, 2), L(1), LD, LD),
    'b1b: eta^-2 L1 (l g5 l) N d': add(inv(ETA, 2), L(1), LL, N, DX),
    'b1c: eta^-2 L1 (l g5 l) N d (trace part)': add(inv(ETA, 2), L(1), LL, N, DX),
    'b2a: eta^-3 L2 (l g5 l)(l g3 D) N': add(inv(ETA, 3), L(2), LL, LD, N),
    'b2b: eta^-3 L2 [(l g5 l) eta_..](l g D) N': add(inv(ETA, 3), L(2), LL, LD, N),
    'b3: eta^-4 L3 (l g5 l)[(l g5 l)eta_..]{N,N}': add(inv(ETA, 4), L(3), LL, LL, N, N),
    # R^a (4.4b)
    'R0: eta^-1 (lb g lb) d': add(inv(ETA), LBL, DX),
    'R1: eta^-2 L1 (l g3 D)': add(inv(ETA, 2), L(1), LD),
    'R2: eta^-3 L2 [(l g5 l) eta](N)': add(inv(ETA, 3), L(2), LL, N),
    # T (4.4c)
    'T: eta^-3 (lb g lb)(lb r)(r r) N': add(inv(ETA, 3), LBL, LBR, RR, N),
    # vertices
    'B = (l g_ab l)': LL,
    'V3 = B R R': add(LL, scale(add(inv(ETA), LBL, DX), 2)),
    'V4 = B T R R': add(LL, add(inv(ETA, 3), LBL, LBR, RR, N), scale(add(inv(ETA), LBL, DX), 2)),
    # Ward/regularization objects
    'Q rho = rho\'(xi) (lambda r)': add(mono(lam=-1, lbar=-1), LAMBDA, R_),
    'J = [Q,E_0]: r d/dlbar': add(R_, mono(wbar=1)),
    'nonminimal regulator xi = l lb': add(LAMBDA, LBAR),
    'nonminimal regulator r theta': R_,
    'CK loop regulator (l D) S': add(LD, S_),
    'CK loop regulator N (r s)': add(N, RS),
    'CK loop regulator N Nbar': add(N, NBAR),
    'CK loop measure lambda^7 d^9 D^I (eq. 3.13)': mono(lam=7),
    'external physical (lambda^3)': mono(lam=3),
    'external gauge parameter (lambda^2)': mono(lam=2),
}
for n in range(0, 23):
    # h_n = (lbar theta)(r theta)^n / xi^(n+1)
    TERMS[f'h_{n}'] = add(LBAR, scale(R_, n), inv(add(LAMBDA, LBAR), n + 1))

MEASURE = {'[dlambda] = lambda^-7 d^23 lambda': (16, None),
           '[dlambdabar] = lbar^-7 d^23 lbar': (16, None),
           '[dr] = lbar^7 d_r^23 (r weight 2)': (7 - 46, None)}
W_MEASURE = sum(v[0] for v in MEASURE.values())          # -7
GH_MEASURE = -7                                          # [dZ] pairs with ghost-7 integrands (lambda^7 theta^9)


def table():
    rows = {}
    for k, m in TERMS.items():
        rows[k] = dict(D=D(m), ghost=gh(m), beta_plus_rho=betarho(m))
        assert D(m) - gh(m) == 2 * betarho(m)
    return rows


def kernel_D_equals_ghost():
    ck = [k for k in TERMS if k.split(':')[0] in ('b0', 'b1a', 'b1b', 'b1c', 'b2a', 'b2b', 'b3', 'R0', 'R1', 'R2', 'T')
          or k.startswith('h_') or k.startswith('B ') or k.startswith('V3') or k.startswith('V4')
          or k.startswith('Q rho') or k.startswith('J ') or k.startswith('external') or k.startswith('CK loop')]
    bad = [k for k in ck if betarho(TERMS[k]) != 0]
    return dict(checked=len(ck), violations=bad)


def apex_exponent_plain(dim_measure_W, top_gh, beta_f, rho_ops, r_total):
    """Ordinary regulated integral of a ghost-top integrand f (no H): E = W + D(f) + 2m, m = r_total - rho."""
    D_f = top_gh + 2 * (beta_f + rho_ops)
    m = r_total - rho_ops
    return dim_measure_W + D_f + 2 * m


def calibrations():
    out = {}
    # 10D Berkovits-Nekrasov: [dlambda] l^-3 d^11 l (8), [dlbar] lbar^-3 d^11 (8), [dr] lbar^3 d_r^11 (3-22): W = -3.
    W10 = 8 + 8 + (3 - 22)
    # integrand lambda^3 * xi^-k (beta = -k, no r): E = 22 - 2k
    ten = [(k, apex_exponent_plain(W10, 3, -k, 0, 11)) for k in range(9, 13)]
    out['10D_BN_pole_bound'] = dict(W=W10, exponents=ten,
                                    largest_convergent_k=max(k for k, E in ten if E > 0))
    assert out['10D_BN_pole_bound']['largest_convergent_k'] == 10      # diverges at (l lb)^-11: BN
    eleven = [(k, apex_exponent_plain(W_MEASURE, 7, -k, 0, 23)) for k in range(21, 25)]
    out['11D_xi_bound'] = dict(W=W_MEASURE, exponents=eleven,
                               largest_convergent_k=max(k for k, E in eleven if E > 0))
    assert out['11D_xi_bound']['largest_convergent_k'] == 22           # Karlsson: power of xi >= -22
    # CK operators have beta + rho = 0: E = 46 - 2 rho_ops
    ck = [(rho, apex_exponent_plain(W_MEASURE, 7, -rho, rho, 23)) for rho in (0, 15, 22, 23)]
    out['CK_amplitude_apex_exponent_vs_operator_r'] = ck
    assert dict(ck)[15] == 16 and dict(ck)[23] == 0
    return out


def shell(rho_word, theta_word, betarho_word=0):
    """E_c apex shell term  int [dZ] (Q rho_eps) h_n J(Omega) X^m  for a Ward word of ghost 6.
    Saturation: r: rho_word + 1 (J) + n (h) + 1 (Q rho) + m = 23;  theta: theta_word + (n+1) + m = 32."""
    res = []
    for m in range(0, 23):
        n = 21 - rho_word - m
        if n < 0 or n > 22:
            continue
        th = theta_word + n + 1 + m
        Dw = 6 + 2 * betarho_word
        E = W_MEASURE + D(TERMS["Q rho = rho'(xi) (lambda r)"]) + D(TERMS[f'h_{n}']) + \
            D(TERMS['J = [Q,E_0]: r d/dlbar']) + Dw + 2 * m
        gh_tot = GH_MEASURE + 1 - 1 + 1 + 6
        res.append(dict(m=m, n=n, theta_total=th, exponent=E, ghost_total=gh_tot))
    return res


def ward_word_ghost(n_ext, loops, n_quartic=0, n_gh=1):
    """Ghost of the integrand of a connected CK word with n_ext externals (n_gh gauge parameters at lambda^2,
    the rest physical at lambda^3), cubic and quartic vertices, b-propagators and one ghost-7 trace per loop
    (pure-spinor delta at coincident points).  Returns ghost and S''-weight (they coincide)."""
    V4 = n_quartic
    # cubic graph relations with quartic vertices: 3 V3 + 4 V4 = 2P + n, P - V3 - V4 + 1 = L
    V3 = n_ext + 2 * loops - 2 - 2 * V4
    P = V3 + V4 + loops - 1
    assert 3 * V3 + 4 * V4 == 2 * P + n_ext and V3 >= 0
    tot = add(scale(TERMS['V3 = B R R'], V3), scale(TERMS['V4 = B T R R'], V4),
              scale(TERMS['b0: eta^-1 (lb g lb)(l g g D) d'], P),
              scale(TERMS['external physical (lambda^3)'], n_ext - n_gh),
              scale(TERMS['external gauge parameter (lambda^2)'], n_gh))
    g = gh(tot) + 7 * loops
    d = D(tot) + 7 * loops
    return dict(n=n_ext, L=loops, quartic=V4, cubic=V3, propagators=P, ghost=g, D=d)


def main():
    rows = table()
    kd = kernel_D_equals_ghost()
    assert not kd['violations']
    cal = calibrations()
    sh_k6 = shell(rho_word=6, theta_word=16)
    crit = [r for r in sh_k6 if r['exponent'] == 0]
    assert crit and crit[0]['n'] == 15 and crit[0]['m'] == 0 and crit[0]['theta_total'] == 32
    assert all(r['exponent'] == 2 * r['m'] for r in sh_k6)
    sh_general = {rho: min(r['exponent'] for r in shell(rho, 10 + rho)) for rho in range(0, 22)}
    assert set(sh_general.values()) == {0}
    # CK loop regulator {Q,chi} terms are beta+rho neutral, so they do not shift the exponent
    sh_loopreg = min(r['exponent'] for r in shell(6, 16, betarho_word=betarho(TERMS['CK loop regulator (l D) S'])))
    assert sh_loopreg == 0
    graphs = [ward_word_ghost(n, L, q, g) for n in (4, 5, 10, 11) for L in (0, 1, 2, 3) for q in (0, 1)
              for g in (0, 1) if n + 2 * L - 2 - 2 * q >= 0]
    assert all(x['D'] == x['ghost'] for x in graphs)
    gh_by_ngh = {}
    for x, g in zip(graphs, [g for n in (4, 5, 10, 11) for L in (0, 1, 2, 3) for q in (0, 1) for g in (0, 1)
                             if n + 2 * L - 2 - 2 * q >= 0]):
        gh_by_ngh.setdefault(g, set()).add(x['ghost'])
    assert gh_by_ngh == {0: {7}, 1: {6}}
    out = dict(
        scaling='S\'\': lambda,lambdabar->s, r->s^2, theta,x fixed; w,wbar->1/s, d/dr->1/s^2',
        factor_table=rows,
        kernels_and_Ward_objects_with_D_equal_ghost=kd,
        measure_weight_total=W_MEASURE,
        calibrations=cal,
        shell_m18_k6=dict(rows=sh_k6, critical=crit),
        shell_min_exponent_by_word_r_degree=sh_general,
        shell_min_exponent_with_CK_loop_regulator_factors=sh_loopreg,
        graph_ghost_counts=graphs,
        integrand_ghost_by_number_of_gauge_parameters={k: sorted(v) for k, v in gh_by_ngh.items()},
    )
    print(json.dumps(out, indent=1))
    return out


if __name__ == '__main__':
    main()
