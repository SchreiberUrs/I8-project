"""C8 (track C, corrected from C0007_sectors: b0 supplies one normal D^I): the sector structure of the pentagon Ward-word cut integrand on A's line lambda(t) = e0 + t e7,
lbar = e31 + e24, from the verified C0005 capacity rules (exact enumeration of operator-order patterns).

Per propagator b in {b0, b1a (r DgD), b1N (r N), b2 (r^2 omega g D), b3 (r^3 omega omega)}; per vertex a loop-side
R in {R0, R1 (r D), R2 (r^2 N)} and an external-side R (acting on Psi_j or Lambda) in {R0, R1, R2}.
Normal D^I capacity (corrected, C0008_capacity): b0 1, b1a: the b1a's together supply at most n_b1a + 1
(one of them can supply 2), b2 1, loop R1 1, all others 0.  Requirement: capacity >= 9.  r-degree m = sum of r-orders
<= 23 (the regulator supplies (r theta)^(23-m)).  Reports, per m: number of patterns, how many are omega-free, the
minimal number of omega's, and the expansion multiplicity of the derivative-free patterns.
"""
import itertools, json
from collections import defaultdict

B = {'b0': (0, 1, 0), 'b1a': (1, None, 0), 'b1N': (1, 0, 1), 'b2': (2, 1, 1), 'b3': (3, 0, 2)}   # (r, cap, omega)
RL = {'R0': (0, 0, 0), 'R1': (1, 1, 0), 'R2': (2, 0, 1)}
RE = {'R0': (0, 0), 'R1': (1, 0), 'R2': (2, 1)}                                                  # (r, omega)


def main():
    # distributions: counts by (m, cap, omega) for the 5 propagators (with the b1a rule) and for the 10 R's
    bdist = defaultdict(int)
    for combo in itertools.product(B, repeat=5):
        r = sum(B[c][0] for c in combo)
        nb1a = sum(1 for c in combo if c == 'b1a')
        cap = sum(B[c][1] for c in combo if c != 'b1a') + (nb1a + 1 if nb1a else 0)
        om = sum(B[c][2] for c in combo)
        bdist[(r, cap, om)] += 1
    rl = defaultdict(int)
    for combo in itertools.product(RL, repeat=5):
        rl[(sum(RL[c][0] for c in combo), sum(RL[c][1] for c in combo), sum(RL[c][2] for c in combo))] += 1
    re = defaultdict(int)
    for combo in itertools.product(RE, repeat=5):
        re[(sum(RE[c][0] for c in combo), sum(RE[c][1] for c in combo))] += 1
    table = defaultdict(lambda: dict(patterns=0, omega_free=0, min_omega=None))
    for (rb, cb, ob), nb in bdist.items():
        for (rr, cr, orr), nr in rl.items():
            if cb + cr < 9:
                continue
            for (re_, oe), ne in re.items():
                m = rb + rr + re_
                if m > 23:
                    continue
                om = ob + orr + oe
                t = table[m]
                t['patterns'] += nb * nr * ne
                if om == 0:
                    t['omega_free'] += nb * nr * ne
                t['min_omega'] = om if t['min_omega'] is None else min(t['min_omega'], om)
    out = {m: table[m] for m in sorted(table)}
    tot = sum(v['patterns'] for v in out.values())
    for m, v in out.items():
        print(m, v)
    print('total patterns', tot)
    # derivative-free (omega-free) sector: only m = 8; its patterns and c-number expansion multiplicity
    free = []
    for combo in itertools.product(['b0', 'b1a'], repeat=5):
        nb = combo.count('b1a')
        for rcombo in itertools.product(['R0', 'R1'], repeat=5):
            j = rcombo.count('R1')
            if j + (nb + 1 if nb else 0) >= 9:
                free.append((combo, rcombo, nb, j))
    mult = sum(11 ** nb for _, _, nb, _ in free)
    print('omega-free patterns with external R0:', len(free), ' sum over patterns of 11^(n_b1a) =', mult)
    json.dump(dict(table={str(m): v for m, v in out.items()}, total_patterns=tot,
                   omega_free_patterns_extR0=len(free), omega_free_cnumber_terms=mult,
                   rules='C0005 capacity rules on A line; b1a group capacity n+1; requirement >= 9; m <= 23'),
              open('C0008-sectors-corrected.json', 'w'), indent=1)


if __name__ == '__main__':
    main()
