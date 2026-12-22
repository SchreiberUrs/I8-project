"""FOLLOWUP-003: P and KP rows of eq. (2) for the mixed pair (metric packet, Y), own quadratic gravitino law.
Own derivation (curved gravitino index, g = eta + H, symmetric vielbein e = 1 + H/2, delta psi_M = D_M eps + (1/12) Gamma_M Fslash eps
- (1/4) (i_M F)slash eps with flat-index F): the (H,C) bilinear part at background eps = 1 is
  (1/24) H_M^b Gamma_b Fslash - (1/24) Gamma_M (D_H F)slash + (1/8)[ i_M(D_H F) - H_M^N i_N F ]slash ,
D_H F = sum over slots of H acting on F; the (H,u) part is the linear spin connection of H acting on the ghost u.
Clifford primitives (gamma, slash, formcontract, formwed_vec, q_even) are imported from the Gate A2 lab via insertion_map."""
from fractions import Fraction as F
from fr_common import im, dual
from k_read import plus
from robust_jk import Y_lift
lab = im.lab
def DH(hfull, Fm):
    """(D_H F)^{abcd} = sum_slots h^{a}_{e} F^{e bcd}, h raised full matrix dict {(a,b):v}, mixed via eta."""
    out = {}
    for m, v in Fm.items():
        ids = [i for i in range(11) if m >> i & 1]
        for pos, e in enumerate(ids):
            # replace index e by a with weight h^{a, dual(e)}
            for (a, b), hv in hfull.items():
                if b != dual(e): continue
                new = [a if q == pos else ids[q] for q in range(4)]
                if len(set(new)) < 4: continue
                s = 1
                srt = sorted(new)
                # sign of permutation new -> sorted
                arr = list(new); 
                for i in range(4):
                    for j in range(i + 1, 4):
                        if arr[i] > arr[j]: s = -s
                lab.accum(out, sum(1 << q for q in srt), s * hv * v)
    return out
def q2_flux(hfull, Fm, eps):
    fs = lab.slash(Fm, eps); DF = DH(hfull, Fm); dfs = lab.slash(DF, eps); out = {}
    for a in range(11):
        t1 = {}
        for (aa, b), hv in hfull.items():
            if aa == a: t1 = lab.spinadd((1, t1), (hv, lab.gamma(b, fs)))
        t2 = lab.gamma(dual(a), dfs)
        t3 = lab.slash(lab.formcontract(DF, a), eps)
        t4 = {}
        for (aa, b), hv in hfull.items():
            if aa == a: t4 = lab.spinadd((1, t4), (hv, lab.slash(lab.formcontract(Fm, dual(b)), eps)))
        s = lab.spinadd((F(1, 24), t1), (-F(1, 24), t2), (F(1, 8), t3), (-F(1, 8), t4))
        for m, v in s.items(): out[('P', (a, m))] = v
    return {k: v for k, v in out.items() if v}
def run(h, xvec, p, label):
    Lu = plus(*[(v, im.include('m', h, xvec, 1 << k)) for k, v in xvec.items()])
    assert set(t for t, _ in Lu) == {'H'}, Lu
    hfull = {}
    for (a, b), v in ((k[1], v) for k, v in Lu.items()):
        hfull[(a, b)] = hfull.get((a, b), 0) + v
        if a != b: hfull[(b, a)] = hfull.get((b, a), 0) + v
    IY = Y_lift(p)
    C = {k[1]: v for k, v in IY.items() if k[0] == 'C'}; u = {k[1]: v for k, v in IY.items() if k[0] == 'u'}
    Fm = lab.formwed_vec(p, C)                         # F = p ^ C (raised), momentum of the Y leg
    flux = q2_flux(hfull, Fm, {0: 1})
    spin = {('P', k): v for k, v in lab.q_even(h, u, hfull, {}).items() if v}   # omega(H) acting on the ghost u
    xs = {5 + k: v for k, v in xvec.items()}                       # x as raised vector (f-axes)
    xp = sum(v * p.get(k, 0) for k, v in xvec.items())
    hp = {a: h.get(a, 0) + p.get(a, 0) for a in range(5)}; hp = {a: v for a, v in hp.items() if v}
    tgt = plus(*[(v, im.include('g', hp, {4: xp}, (1 << k) | 48)) for k, v in xvec.items()],
               (1, im.include('m', hp, {4: -4 * xp * xp}, 15)))
    I2 = {('H', (min(a, b), max(a, b))): 0 for a in xs for b in xs}
    for a, va in xs.items():
        for b, vb in xs.items():
            if a <= b: I2[('H', (a, b))] = I2.get(('H', (a, b)), 0) + (va * vb if a == b else va * vb)
    I2 = {k: v for k, v in I2.items() if v}
    DI2 = im.differential(hp, I2)
    P_t = {k: v for k, v in tgt.items() if k[0] == 'P'}
    P_D = {k: v for k, v in DI2.items() if k[0] == 'P'}
    lhs = plus((1, flux), (1, spin), (1, P_D))
    print(label, ': spin-connection term (H,u) is', 'zero' if not spin else 'NONZERO', '| P-row: Q2 + D(I2) == I1 l2 :', lhs == P_t,
          '| #P entries target', len(P_t), flush=True)
    if lhs != P_t:
        diff = plus((1, lhs), (-1, P_t)); print('   first differences', list(diff.items())[:4])
        # try to fit a multiple of the flux term
        for c in (F(-1), F(2), F(-2), F(1, 2), F(-1, 2)):
            if plus((c, flux), (1, spin), (1, P_D)) == P_t: print('   matches with flux-term factor', c)
    print('   KP rows: target', sum(1 for k in tgt if k[0] == 'KP'), ', D(I2)', sum(1 for k in DI2 if k[0] == 'KP'),
          '(Q2 has no KP row on antifield-free inputs)')
    # Maxwell row formula of stage 8: Witt lowering of 2 i_{h+p} F', F' = x ^ i_x F
    Fp = lab.formwed_vec(xs, im.interior(xs, Fm))
    kc = im.flat_form(plus((2, im.interior(hp, Fp))))
    print('   KC row equals the Witt lowering of 2 i_{h+p} F\' :', {k: v for k, v in kc.items() if v} == {k[1]: v for k, v in tgt.items() if k[0] == 'KC'})
run({1: 1}, {0: F(1)}, {0: -1, 1: -1, 2: -1}, 'packet A (x=f1, h=e2, p=-e1-e2-e3)')
run({0: 1}, {1: F(1)}, {1: -1, 2: -1, 3: -1}, 'packet B (x=f2, h=e1, p=-e2-e3-e4)')
run({1: 1}, {0: F(1), 2: F(2)}, {0: -1, 2: -1, 3: -1}, 'packet C (x=f1+2f3, h=e2, p=-e1-e3-e4)')
