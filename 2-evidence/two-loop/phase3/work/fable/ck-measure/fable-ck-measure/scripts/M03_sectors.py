#!/usr/bin/env python3
"""
M03_sectors.py -- pattern counts by integrand r-degree m ("sectors") under track C's capacity rules,
for (1) the one-loop pentagon Lambda-word (validation against REPORT-C-0008's corrected table),
    (2) one-loop pentagon K-words (one line carries two b's),
    (3) two-loop skeletons (theta graph with n1,n2,n3 outer vertices on its three chains).

Rules taken from track C (REPORT-C-0005 C5.2.6, REPORT-C-0007 C7.2.1, erratum in REPORT-C-0008):
  operator terms and their (r-degree, normal-D^I capacity):
     b0 (0,1)   b1a (1, pair rule)   b1N (1,0)   b2 (2,1)   b3 (3,0)
     loop-side R0 (0,0)  R1 (1,1)  R2 (2,0)       external R0/R1/R2: r-degree 0/1/2, no loop capacity
  pair rule: x >= 1 terms b1a on lines carrying the same loop variable supply x+1 together.
  A loop needs 9 normal D^I (CK 1212.5175 eq. (3.13)); m <= 23.
  omega-free pattern: no b1N, b2, b3, R2.
Two-loop extension (REPORT-ck-measure Sec. 2.3; stated assumptions):
  chains c = 1,2,3 carry the loop variables D_1, D_2, D_1+D_2.  Nine normal D_1 slots and nine normal
  D_2 slots must be filled.  Rows from chain 1 fill D_1 slots only, rows from chain 2 fill D_2 slots only,
  rows from chain 3 fill either.  Vanishing rules (i), (ii) are stated above the function feasible().
  Outer vertices as in C: one R on the external leg, one on a loop leg of the same chain.
  The two inner vertices carry two R's on two different chain ends (3 choices of the pair).
K-words (part 2): the line with two (three) b's is enumerated for a GENERIC second b-ghost b', i.e. its
  rows are counted as independent of those of b.  For b' sharing b0 and b1a with b (all b^2-type
  insertions) the D^3 part of b0 b1a + b1a b0 cancels and the line supplies fewer rows; the counts of
  part 2 are then upper bounds and m_min is larger (see the report).
Nothing here evaluates an integrand; these are counts of operator patterns only.
"""
import sys, json
from itertools import product
from collections import Counter
from math import comb

LINE = {"b0": (0, "one"), "b1a": (1, "pair"), "b1N": (1, "none"), "b2": (2, "one"), "b3": (3, "none")}
RLOOP = {"R0": (0, 0), "R1": (1, 1), "R2": (2, 0)}
REXT = {"R0": 0, "R1": 1, "R2": 2}
OMEGA = {"b1N", "b2", "b3", "R2"}
MMAX = 23

def line_supply(names):
    one = sum(1 for n in names if LINE[n][1] == "one")
    x = sum(1 for n in names if LINE[n][1] == "pair")
    return one + ((x + 1) if x >= 1 else 0)

# ---------------------------------------------------------------- (1) one-loop n-gon, Lambda-word
def one_loop(nl=5, need=9):
    tot, free = Counter(), Counter()
    for n0 in range(nl + 1):
        for x in range(nl + 1 - n0):
            for nN in range(nl + 1 - n0 - x):
                for n2 in range(nl + 1 - n0 - x - nN):
                    n3 = nl - n0 - x - nN - n2
                    wl = comb(nl, n0) * comb(nl - n0, x) * comb(nl - n0 - x, nN) * comb(nl - n0 - x - nN, n2)
                    ml = x + nN + 2 * n2 + 3 * n3
                    capl = n0 + n2 + ((x + 1) if x >= 1 else 0)
                    for y in range(nl + 1):
                        for l2 in range(nl + 1 - y):
                            if capl + y < need: continue
                            wr = comb(nl, y) * comb(nl - y, l2)
                            for z in range(nl + 1):
                                for e2 in range(nl + 1 - z):
                                    m = ml + y + 2 * l2 + z + 2 * e2
                                    if m > MMAX: continue
                                    w = wl * wr * comb(nl, z) * comb(nl - z, e2)
                                    tot[m] += w
                                    if nN == n2 == n3 == l2 == e2 == 0: free[m] += w
    return tot, free

# ---------------------------------------------------------------- (2) one-loop pentagon K-word
def one_loop_K(nl=5, need=9, nb_on_K=2, drop_b0b0=True):
    """One fixed line carries nb_on_K b-terms (K = b b' or b b b); the other nl-1 lines one each.
    All nl external legs physical.  Returns Counter[(m, n_act)] and the omega-free one.
    drop_b0b0: adjacent b0 b0 on the K line vanishes when both are the same b (b0^2 = 0)."""
    tot, free = Counter(), Counter()
    names = list(LINE)
    for Kterms in product(names, repeat=nb_on_K):
        if drop_b0b0 and any(Kterms[i] == Kterms[i + 1] == "b0" for i in range(nb_on_K - 1)): continue
        for rest in product(names, repeat=nl - 1):
            allb = Kterms + rest
            ml = sum(LINE[n][0] for n in allb)
            capl = line_supply(allb)
            omega_l = any(n in OMEGA for n in allb)
            for y in range(nl + 1):
                for l2 in range(nl + 1 - y):
                    if capl + y < need: continue
                    wr = comb(nl, y) * comb(nl - y, l2)
                    for z in range(nl + 1):
                        for e2 in range(nl + 1 - z):
                            m = ml + y + 2 * l2 + z + 2 * e2
                            if m > MMAX: continue
                            w = wr * comb(nl, z) * comb(nl - z, e2)
                            tot[(m, z)] += w
                            if not omega_l and l2 == 0 and e2 == 0: free[(m, z)] += w
    return tot, free

# ---------------------------------------------------------------- (3) two loops
# Row bookkeeping.  Chain 1 carries D_1, chain 2 carries D_2, chain 3 carries D_3 = D_1 + D_2.
# A row from chain 1 can only fill a normal D_1 slot ("type A"), from chain 2 a D_2 slot ("B");
# a row from chain 3 ("C") can fill either.  Nine slots of each kind must be filled; surplus rows
# act on the fields (C's "defects"), which is allowed.
# Vanishing rules used (all are the symmetry arguments of CK 1212.5175 Sec. 3.4.1, applied per variable):
#  (i)   b1a = f^{ijk}(D g_ijk D), f odd and r-linear: two b1a with all four D's in the same variable
#        vanish.  So per chain at most one b1a supplies two rows (x b1a supply x+1), and the two rows of
#        the chain-3 double may both go to D_1 only if chain 1 has no double (same for D_2 / chain 2).
#  (ii)  a vertex (lam g_ab lam) R^a R^b with both R = R1 cannot put both rows into the same variable.
#        Outer vertices follow C's convention (one R on the external leg, one on a loop leg).
def chain_dist(P, n):
    """Counter over (m, singles, x, omega_free, n_act) for a chain with P propagators, n outer vertices."""
    d = Counter()
    names = list(LINE)
    for ls in product(names, repeat=P):
        ml = sum(LINE[v][0] for v in ls)
        singles_l = sum(1 for v in ls if LINE[v][1] == "one")
        x = sum(1 for v in ls if LINE[v][1] == "pair")
        om_l = any(v in OMEGA for v in ls)
        for rl in product(RLOOP, repeat=n):
            mr = sum(RLOOP[v][0] for v in rl); sr = sum(RLOOP[v][1] for v in rl); om_r = any(v in OMEGA for v in rl)
            for re in product(REXT, repeat=n):
                me = sum(REXT[v] for v in re); om_e = any(v in OMEGA for v in re)
                nact = sum(1 for v in re if v == "R1")
                d[(ml + mr + me, singles_l + sr, x, not (om_l or om_r or om_e), nact)] += 1
    return d

def theta_dist():
    """Two inner vertices. Counter over (m, forced1, forced2, freeC, omega_free)."""
    th = Counter()
    pairs = [(0, 1), (0, 2), (1, 2)]
    one = Counter()
    for p in pairs:
        for r1, r2 in product(RLOOP, repeat=2):
            m = RLOOP[r1][0] + RLOOP[r2][0]; om = (r1 in OMEGA) or (r2 in OMEGA)
            rows = [ch for ch, r in ((p[0], r1), (p[1], r2)) if r == "R1"]
            f1 = f2 = fc = 0
            if len(rows) == 2:
                if p == (0, 1): f1, f2 = 1, 1
                elif p == (0, 2): f1, f2 = 1, 1        # A row -> D_1, C row forced to D_2
                else: f1, f2 = 1, 1                    # B row -> D_2, C row forced to D_1
            elif len(rows) == 1:
                if rows[0] == 0: f1 = 1
                elif rows[0] == 1: f2 = 1
                else: fc = 1
            one[(m, f1, f2, fc, not om)] += 1
    for (ma, a1, a2, ac, fa), wa in one.items():
        for (mb, b1, b2, bc, fb), wb in one.items():
            th[(ma + mb, a1 + b1, a2 + b2, ac + bc, fa and fb)] += wa * wb
    return th

def feasible(s1, x1, s2, x2, s3, x3, f1, f2, fc):
    """Can 9 normal D_1 slots and 9 normal D_2 slots be filled?  Rules (i), (ii) above.
    A rows (D_1 only): s1 + x1 + d1 + f1, d1 = 1 iff chain 1 uses its double (needs x1 >= 1).
    B rows (D_2 only): s2 + x2 + d2 + f2.
    C rows (either):   c0 = s3 + x3 + fc, plus one extra row if chain 3 uses its double (x3 >= 1);
                       the two rows of that double may not both go to a variable whose own chain
                       already uses a double."""
    c0 = s3 + x3 + fc
    for d1 in ((1, 0) if x1 >= 1 else (0,)):
        for d2 in ((1, 0) if x2 >= 1 else (0,)):
            n1 = max(0, 9 - (s1 + x1 + d1 + f1))
            n2 = max(0, 9 - (s2 + x2 + d2 + f2))
            if n1 + n2 <= c0: return True
            if x3 >= 1 and n1 + n2 == c0 + 1:
                if (n1 >= 1 and n2 >= 1) or (n2 == 0 and d1 == 0) or (n1 == 0 and d2 == 0): return True
    return False

def two_loop(n1, n2, n3, mcut=MMAX):
    cc = [chain_dist(n + 1, n) for n in (n1, n2, n3)]
    th = theta_dist()
    tot, free, nact_dist = Counter(), Counter(), Counter()
    items = [sorted(c.items()) for c in cc]
    for (ma, sa, xa, fa, na), wa in items[0]:
        if ma > mcut: break
        for (mb, sb, xb, fb, nb), wb in items[1]:
            if ma + mb > mcut: break
            for (mc, sc, xc, fc_, nc), wc in items[2]:
                if ma + mb + mc > mcut: break
                for (mt, f1, f2, fcr, ft), wt in th.items():
                    m = ma + mb + mc + mt
                    if m > mcut: continue
                    if not feasible(sa, xa, sb, xb, sc, xc, f1, f2, fcr): continue
                    w = wa * wb * wc * wt
                    tot[m] += w
                    if fa and fb and fc_ and ft: free[m] += w
                    nact_dist[(m, na + nb + nc)] += w
    return tot, free, nact_dist

def max_supply(n1, n2, n3):
    """Largest number of loop D rows any pattern can supply (for comparison with Karlsson (4.11): 10 + 2j)."""
    best = 0
    for n in (n1, n2, n3):
        best += (n + 1) + 1 + n          # one row per propagator, one double per chain, one R1 per outer vertex
    return best + 4                      # two inner vertices, two R1 each

def minimal_multisets(n1, n2, n3, mmin):
    """Distinct operator multisets of the sector m = mmin (refined rules), for the report."""
    names = list(LINE)
    def chain_full(P, n):
        d = {}
        for ls in product(names, repeat=P):
            ml = sum(LINE[v][0] for v in ls)
            if ml > mmin: continue
            sl = sum(1 for v in ls if LINE[v][1] == "one"); x = sum(1 for v in ls if LINE[v][1] == "pair")
            for rl in product(RLOOP, repeat=n):
                mr = sum(RLOOP[v][0] for v in rl); sr = sum(RLOOP[v][1] for v in rl)
                if ml + mr > mmin: continue
                for re in product(REXT, repeat=n):
                    me = sum(REXT[v] for v in re)
                    if ml + mr + me > mmin: continue
                    d.setdefault((ml + mr + me, sl + sr, x), Counter())[
                        (tuple(sorted(ls)), tuple(sorted(rl)), tuple(sorted(re)))] += 1
        return d
    ch = [chain_full(n + 1, n) for n in (n1, n2, n3)]
    pairs = [(0, 1), (0, 2), (1, 2)]
    inner = Counter()
    for (pa, ra1, ra2), (pb, rb1, rb2) in product(product(pairs, RLOOP, RLOOP), repeat=2):
        m = 0; f1 = f2 = fc = 0
        for (p_, r1, r2) in ((pa, ra1, ra2), (pb, rb1, rb2)):
            m += RLOOP[r1][0] + RLOOP[r2][0]
            rows = [c for c, r in ((p_[0], r1), (p_[1], r2)) if r == "R1"]
            if len(rows) == 2: f1 += 1; f2 += 1
            elif len(rows) == 1:
                if rows[0] == 0: f1 += 1
                elif rows[0] == 1: f2 += 1
                else: fc += 1
        inner[(m, f1, f2, fc, tuple(sorted((ra1, ra2, rb1, rb2))))] += 1
    found = Counter()
    for kA, dA in ch[0].items():
        for kB, dB in ch[1].items():
            if kA[0] + kB[0] > mmin: continue
            for kC, dC in ch[2].items():
                mabc = kA[0] + kB[0] + kC[0]
                if mabc > mmin: continue
                for (mt, f1, f2, fc, rdesc), wt in inner.items():
                    if mabc + mt != mmin: continue
                    if not feasible(kA[1], kA[2], kB[1], kB[2], kC[1], kC[2], f1, f2, fc): continue
                    for a_, wa in dA.items():
                        for b_, wb in dB.items():
                            for c_, wc in dC.items():
                                found[(tuple(sorted(a_[0] + b_[0] + c_[0])), tuple(sorted(a_[1] + b_[1] + c_[1])), rdesc,
                                       tuple(sorted(a_[2] + b_[2] + c_[2])))] += wa * wb * wc * wt
    return found

if __name__ == "__main__":
    out = {}
    # (1)
    tot, free = one_loop()
    C_tot = [55, 401, 2045, 7400, 21830, 53055, 110847, 200215, 318665, 447825, 561205, 626498]
    C_free = [55, 401, 1335, 2695, 3680, 3570, 2502, 1260, 445, 105, 15, 1]
    mine_tot = [tot[m] for m in range(4, 16)]; mine_free = [free[m] for m in range(4, 16)]
    ok = (mine_tot == C_tot and mine_free == C_free and sum(tot[m] for m in range(16, 24)) == 2304212
          and sum(tot.values()) == 4654253 and min(tot) == 4)
    print("(1) one-loop pentagon Lambda-word, patterns by m = 4..15:", mine_tot)
    print("    omega-free:", mine_free, "| m=16..23:", sum(tot[m] for m in range(16, 24)), "| total:", sum(tot.values()))
    print("    reproduces REPORT-C-0008 corrected table exactly:", ok)
    out["one_loop_pentagon"] = {"by_m": {m: tot[m] for m in sorted(tot)}, "omega_free": {m: free[m] for m in sorted(free)},
                                "matches_C0008": ok}
    for nl in (4, 6):
        t, f = one_loop(nl=nl)
        print(f"    n = {nl}-gon: m_min = {min(t)}, patterns at m_min = {t[min(t)]}")
        out[f"one_loop_{nl}gon_mmin"] = [min(t), t[min(t)]]

    # (2)
    for nb, label in ((2, "K = b b' (two b's on one line)"), (3, "b^3 on one line")):
        t, f = one_loop_K(nb_on_K=nb)
        ms = sorted({m for (m, z) in t})
        mmin = ms[0]
        print(f"(2) pentagon, {label}: m_min = {mmin}")
        rows = {}
        for m in ms[:6]:
            row = {z: t[(m, z)] for z in range(6) if t[(m, z)]}
            rowf = {z: f[(m, z)] for z in range(6) if f[(m, z)]}
            rows[m] = {"patterns_by_n_act": row, "omega_free_by_n_act": rowf}
            print(f"    m = {m}: patterns by n_act (external R1) {row}; omega-free {rowf}")
        out[f"pentagon_K_nb{nb}"] = {"m_min": mmin, "rows": rows}

    # (3)
    for skel, name, mcut in (((2, 2, 0), "planar double box, 4 legs", MMAX), ((2, 1, 1), "non-planar double box, 4 legs", MMAX),
                             ((3, 1, 0), "4 legs, triangle sub-loop", MMAX), ((4, 0, 0), "4 legs, bubble sub-loop", MMAX),
                             ((3, 0, 1), "4 legs, (3,0,1)", MMAX), ((1, 1, 2), "4 legs, (1,1,2)", MMAX),
                             ((3, 2, 0), "5 legs (3,2,0)", 12), ((2, 2, 1), "5 legs (2,2,1)", 12), ((3, 1, 1), "5 legs (3,1,1)", 12),
                             ((2, 2, 2), "6 legs (2,2,2)", 10), ((3, 3, 0), "6 legs (3,3,0)", 10)):
        t, f, nd = two_loop(*skel, mcut=mcut)
        ms_ = max_supply(*skel)
        if not t:
            print(f"(3) two loops {skel} [{name}]: no pattern fills 9 + 9 normal D slots (m <= {mcut}); max rows {ms_} = 10 + 2j")
            out[f"two_loop_{skel}"] = {"name": name, "max_rows": ms_, "m_min": None, "mcut": mcut}
            continue
        mmin = min(t)
        print(f"(3) two loops {skel} [{name}]: max rows {ms_} = 10 + 2j, m_min = {mmin}  (enumerated to m <= {mcut})")
        print("    patterns by m:", {m: t[m] for m in sorted(t)})
        print("    omega-free   :", {m: f[m] for m in sorted(f)})
        print("    lowest sector by n_act:", {na: w for (m, na), w in sorted(nd.items()) if m == mmin})
        out[f"two_loop_{skel}"] = {"name": name, "max_rows": ms_, "m_min": mmin, "mcut": mcut,
                                   "by_m": {m: t[m] for m in sorted(t)}, "omega_free": {m: f[m] for m in sorted(f)},
                                   "by_m_nact": {f"{m},{na}": w for (m, na), w in sorted(nd.items()) if m <= mmin + 2}}
    # relabelling check (basis independence of the count) and the minimal multisets
    t202, _, _ = two_loop(2, 0, 2)
    print("    relabelling check: (2,0,2) planar with chain 2 shared ->", {m: t202[m] for m in sorted(t202)[:3]},
          "| equals (2,2,0):", all(t202[m] == out["two_loop_(2, 2, 0)"]["by_m"][m] for m in t202))
    out["relabelling_check_planar"] = all(t202[m] == out["two_loop_(2, 2, 0)"]["by_m"][m] for m in t202)
    for skel in ((2, 2, 0), (2, 1, 1)):
        found = minimal_multisets(*skel, mmin=11)
        print(f"    minimal sector m = 11 of {skel}: operator multisets (lines | outer loop-side R | inner R | external R):")
        for k, w in found.items(): print("       ", w, "x", k)
        out[f"two_loop_{skel}_minimal_multisets"] = [[w, [list(x) for x in k]] for k, w in found.items()]
    if len(sys.argv) > 1:
        json.dump(out, open(sys.argv[1], "w"), indent=1, default=str)
