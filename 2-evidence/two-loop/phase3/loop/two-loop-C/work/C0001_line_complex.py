"""C1.2 (track C): chain-level component test of the strict one-loop gravitino pentagon cut.

Builds, at each of the five cut lines of A's native fixture, the off-shell component
line complex  ghost(32) -> field(352) -> eom(352) -> Noether(32)  with
  gauge map  G_j : eps -> (k_j)_a eps,
  RS map     K_j : psi_c -> Gamma^{abc} (k_j)_b psi_c,
  Noether    Gt_j: o^a -> (k_j)_a o^a,
and checks exactly (over Q):
  (1) conventions: K_j L_j = 0, K_j G_j = 0, Gt_j K_j = 0; ranks; dim H(field) = dim H(eom) = 128;
  (2) A's numerators N_j(q) = cut_projector(k_j,q)/(9 d^2): K_j N_j = 0, N_j K_j = 0;
  (3) Ward identities of the five actual vertices on the cut (right, left, double gauge);
  (4) chain-level Lefschetz identity for arbitrary gauge-modified numerators;
  (5) little-group slides of D and C across a cut line.
Reads A's fixture modules (copied read-only). Exact rational arithmetic (python-flint).
"""
import os as _os, sys as _sys
_A = _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..', 'two-loop-A', 'work')
if _os.path.isdir(_A):
    _sys.path.insert(0, _os.path.abspath(_A))   # A's fixture modules, read-only

import json, sys, random, hashlib
from fractions import Fraction
import numpy as np
from flint import fmpq, fmpq_mat as Mat, fmpz_mat
import physical_gravitino_cut as fx
import A0017_physical_cut as pc

S = fx.SIG
AX = range(11)


def mat_np(a):
    return Mat(a.tolist())


def gamma_up(a):
    return S[a] * pc.G[a]


def lower(v):
    return tuple(S[i] * x for i, x in enumerate(v))


def blocks_to_mat(blk, rows, cols, rdim, cdim):
    """blk[(i,j)] -> numpy int64 rdim x cdim block; assemble integer matrix."""
    out = np.zeros((rows * rdim, cols * cdim), dtype=object)
    for (i, j), b in blk.items():
        out[i*rdim:(i+1)*rdim, j*cdim:(j+1)*cdim] = b
    return Mat(out.tolist())


def rs_operator(k):
    """(K psi)^a = Gamma^{abc} k_b psi_c, psi lower index, output upper index."""
    kl = lower(k)
    blk = {}
    for a in AX:
        for c in AX:
            m = np.zeros((32, 32), dtype=np.int64)
            for b in AX:
                if kl[b] == 0 or len({a, b, c}) < 3:
                    continue
                # pc.G[a] are upper-index gammas (slash(p)=sum S_i p^i G_i); blade = antisymmetrized product
                m += kl[b] * pc.blade((a, b, c))
            blk[(a, c)] = m
    return blocks_to_mat(blk, 11, 11, 32, 32)


def gauge_map(k):
    kl = lower(k)
    blk = {(a, 0): kl[a] * np.eye(32, dtype=np.int64) for a in AX}
    return blocks_to_mat(blk, 11, 1, 32, 32)


def noether_map(k):
    kl = lower(k)
    blk = {(0, a): kl[a] * np.eye(32, dtype=np.int64) for a in AX}
    return blocks_to_mat(blk, 1, 11, 32, 32)


def numerator(k, q):
    n, d = fx.cut_projector(k, q)
    return Mat(n.tolist()) / d


def zero(m):
    return all(m[i, j] == 0 for i in range(m.nrows()) for j in range(m.ncols()))


def trace(m):
    return sum((m[i, i] for i in range(m.nrows())), fmpq(0))


def rank(m):
    return m.rank()


def kernel_basis(m):
    """Columns spanning the right kernel of m (exact)."""
    rr, r = m.rref()
    piv = []
    row = 0
    for j in range(m.ncols()):
        if row < r and rr[row, j] != 0:
            piv.append(j)
            row += 1
    free = [j for j in range(m.ncols()) if j not in piv]
    out = Mat(m.ncols(), len(free))
    for c, f in enumerate(free):
        out[f, c] = 1
        for i, p in enumerate(piv):
            out[p, c] = -rr[i, f]
    return out


def hcat(a, b):
    out = Mat(a.nrows(), a.ncols() + b.ncols())
    for i in range(a.nrows()):
        for j in range(a.ncols()):
            out[i, j] = a[i, j]
        for j in range(b.ncols()):
            out[i, a.ncols() + j] = b[i, j]
    return out


def rand_mat(rng, r, c, lo=-3, hi=3):
    return Mat(r, c, [rng.randint(lo, hi) for _ in range(r * c)])



def left_kernel_rows(m):
    """Rows r with r*m = 0, as a matrix whose rows span the left kernel."""
    return kernel_basis(m.transpose()).transpose()


def lefschetz(N, V, G, Gt, K, rng, lines):
    """Gauge-modify the numerators on the given lines:
       N' = N + G A + B Gt, A rows in leftker(K), B columns in ker(K).
       Returns traces and the induced ghost-sector maps."""
    Np = []
    for j in range(5):
        if j in lines:
            lk = left_kernel_rows(K[j])            # 160 x 352
            kk = kernel_basis(K[j])                # 352 x 160
            A = rand_mat(rng, 32, lk.nrows()) * lk
            B = kk * rand_mat(rng, kk.ncols(), 32)
            Np.append(N[j] + G[j] * A + B * Gt[j])
        else:
            Np.append(N[j])
    X = [Np[i] * V[i] for i in range(5)]
    # induced ghost maps: X_i G_{i+1} = G_i Y_i  (G_i has full column rank)
    Y, preserves = [], True
    for i in range(5):
        j = (i + 1) % 5
        img = X[i] * G[j]
        # solve G_i Y = img using the 32 rows a=? : G_i block rows are (k_i)_a * I; pick a with (k_i)_a != 0
        kl = lower(fx.momenta(fx.vector({2: 3, 7: 5}))[1][i])
        a = next(a for a in AX if kl[a])
        Yi = Mat(32, 32, [img[32*a + r, c] / kl[a] for r in range(32) for c in range(32)])
        preserves = preserves and (G[i] * Yi == img)
        Y.append(Yi)
    def cyc(ms):
        out = ms[0]
        for m in ms[1:]:
            out = out * m
        return trace(out)
    t_field = cyc(X)
    t_ghost = cyc(Y)
    return dict(lines_modified=sorted(lines), gauge_preserving=preserves,
                trace_field_352=str(t_field), trace_ghost_32=str(t_ghost),
                field_minus_ghost=str(t_field - t_ghost),
                numerators_still_on_shell=all(zero(K[j] * Np[j]) and zero(Np[j] * K[j]) for j in range(5)))


def screen_basis(k, q):
    """Rational orthogonal basis of {v : v.k = v.q = 0} (signature (5,4))."""
    from A0016_geometry import kernel
    ker = kernel([[S[i] * p[i] for i in AX] for p in (k, q)], 11)
    vecs = [[Fraction(x) for x in v] for v in ker]
    dot = lambda a, b: sum(S[i] * a[i] * b[i] for i in AX)
    out = []
    pool = vecs[:]
    while pool:
        # choose a non-isotropic combination after projecting out previous vectors
        cand = None
        for v in pool:
            w = v[:]
            for e in out:
                c = dot(w, e) / dot(e, e)
                w = [x - c * y for x, y in zip(w, e)]
            if dot(w, w) != 0:
                cand = (v, w)
                break
        if cand is None:
            # all isotropic: add two pool vectors
            v = [x + y for x, y in zip(pool[0], pool[1])]
            pool.append(v)
            continue
        pool.remove(cand[0])
        # re-project remaining pool later
        out.append(cand[1])
    assert len(out) == 9
    assert all(dot(out[i], out[j]) == 0 for i in range(9) for j in range(i))
    return out, dot


def rotation_generators(k, q):
    """Total so(screen) generators acting on field space (lower index) and eom space (upper index)."""
    E, dot = screen_basis(k, q)
    # order basis: positive-norm first then negative-norm, as in A's (5,4) screen convention
    E.sort(key=lambda e: -int(dot(e, e) > 0))
    sig = [1 if dot(e, e) > 0 else -1 for e in E]
    def sl(v):
        m = np.zeros((32, 32), dtype=object)
        for i in AX:
            if v[i]:
                m = m + S[i] * v[i] * pc.G[i].astype(object)
        return m
    def J(a, b):
        ea, eb = E[a], E[b]
        # vector rotation on upper index: M v = ea (eb.v) - eb (ea.v)
        M = [[ea[r] * S[c] * eb[c] - eb[r] * S[c] * ea[c] for c in AX] for r in AX]
        sp = (sl(ea).dot(sl(eb)) - sl(eb).dot(sl(ea))) / 4
        return M, sp
    return E, sig, J


def total_ops(M, sp, sgn):
    """field (lower index): -M^T x 1 + 1 x sgn*sp ; eom (upper index): M x 1 + 1 x sgn*sp."""
    I32 = np.eye(32, dtype=object)
    I11 = np.eye(11, dtype=object)
    Mn = np.array(M, dtype=object)
    sp = np.array(sp, dtype=object) * sgn
    F = np.kron(-Mn.T, I32) + np.kron(I11, sp)
    O = np.kron(Mn, I32) + np.kron(I11, sp)
    conv = lambda a: Mat(a.shape[0], a.shape[1], [fmpq(Fraction(x).numerator, Fraction(x).denominator) for x in a.flatten()])
    return conv(F), conv(O)


def setup():
    p, k = fx.momenta(fx.vector({2: 3, 7: 5}))
    V = [pc.flux_vertex(pi, pol) for pi, pol in zip(p, fx.POLS)]
    return p, k, V


def main():
    rng = random.Random(20261120)
    p, k, V = setup()
    out = {}
    q = fx.vector({2: 1, 7: 1})
    frames = [pc.physical_screen(ki, q) for ki in k]
    K = [rs_operator(kj) for kj in k]
    G = [gauge_map(kj) for kj in k]
    Gt = [noether_map(kj) for kj in k]
    N = [numerator(kj, q) for kj in k]
    # (1) conventions and cohomology dimensions
    conv = []
    for j in range(5):
        L, R = frames[j]
        P = L * R
        c = dict(KL_zero=zero(K[j] * L), KG_zero=zero(K[j] * G[j]), GtK_zero=zero(Gt[j] * K[j]),
                 rank_G=rank(G[j]), rank_K=rank(K[j]), rank_Gt=rank(Gt[j]),
                 rank_LR=rank(P), RL_is_identity=(R * L == Mat(128,128,[int(i==j) for i in range(128) for j in range(128)])))
        c['H_field'] = 352 - c['rank_K'] - c['rank_G']
        c['H_eom'] = 352 - c['rank_K'] - c['rank_Gt']
        conv.append(c)
    assert all(c['KL_zero'] and c['KG_zero'] and c['GtK_zero'] for c in conv)
    assert all(c['H_field'] == 128 and c['H_eom'] == 128 for c in conv)
    out['line_complexes'] = conv[0] | dict(identical_for_all_five_lines=all(c == conv[0] for c in conv))
    # (2) numerator properties
    num = []
    for j in range(5):
        L, R = frames[j]
        num.append(dict(KN_zero=zero(K[j] * N[j]), NK_zero=zero(N[j] * K[j]),
                        rank_N=rank(N[j]), N_image_in_span_L=(rank(Mat.hstack(L, N[j]) if hasattr(Mat,'hstack') else hcat(L, N[j])) == 128),
                        N_equals_LR=(N[j] == L * R)))
    out['numerators'] = num[0] | dict(identical_for_all_five_lines=all(x == num[0] for x in num))
    # physical trace in numerator form
    X = [N[i] * V[i] for i in range(5)]
    prodX = X[0]
    for i in range(1, 5):
        prodX = prodX * X[i]
    tr_phys = trace(prodX)
    out['trace_numerator_form'] = str(tr_phys)
    assert tr_phys == 16307453952
    # (3) Ward identities of the actual vertices on the cut
    ward = []
    for i in range(5):
        j = (i + 1) % 5
        right = N[i] * V[i] * G[j]              # physical reader on line i, gauge input from line i+1
        left = Gt[i] * V[i] * frames[j][0]       # gauge reader on line i, physical input from line i+1
        double = Gt[i] * V[i] * G[j]             # gauge reader, gauge input
        # does V map gauge modes into eom-space modulo im K_i (i.e. in Noether-orthogonal + exact)?
        ward.append(dict(right_physical_reader_kills_gauge_input=zero(right),
                         left_gauge_reader_kills_physical_input=zero(left),
                         double_gauge_element_zero=zero(double),
                         double_gauge_rank=rank(double)))
    out['vertex_ward'] = ward

    # (3b) strong Ward identities: V_i maps gauge modes of line i+1 into im K_i,
    # and Gt_i V_i factors through K_{i+1} (row space).
    strong = []
    for i in range(5):
        j = (i + 1) % 5
        VG = V[i] * G[j]
        right_strong = rank(hcat(K[i], VG)) == rank(K[i])
        GV = Gt[i] * V[i]
        left_strong = rank(hcat(K[j].transpose(), GV.transpose())) == rank(K[j])
        strong.append(dict(V_gauge_in_im_K=right_strong, Noether_V_in_rowspace_K=left_strong))
    assert all(s['V_gauge_in_im_K'] and s['Noether_V_in_rowspace_K'] for s in strong)
    out['vertex_ward_strong'] = strong

    # (4) chain-level Lefschetz identity with gauge-modified numerators
    lef = [lefschetz(N, V, G, Gt, K, rng, set(ls)) for ls in ([1], [1, 3], [0, 1, 2, 3, 4])]
    for r in lef:
        assert r['gauge_preserving'] and r['numerators_still_on_shell']
        assert Fraction(r['field_minus_ghost']) == 16307453952
    out['lefschetz'] = lef
    # (5) little-group slides across line j = 1 (between corner 0 and corner 1)
    j = 1
    E, sig, J = rotation_generators(k[j], q)
    # fix the relative sign of the spinor part by covariance of the RS operator
    sgn = None
    for s in (1, -1):
        F, O = total_ops(*J(0, 1), s)
        if zero(O * K[j] - K[j] * F):
            sgn = s
            break
    assert sgn is not None
    gens = {}
    def comb(pairs):
        Ft, Ot = Mat(352, 352), Mat(352, 352)
        for (a, b, w) in pairs:
            F, O = total_ops(*J(a, b), sgn)
            Ft += w * F
            Ot += w * O
        return Ft, Ot
    gens['D'] = comb([(0, 1, 1), (2, 3, 2), (4, 5, 3), (6, 7, 5)])
    gens['C'] = comb([(0, 8, 1), (2, 8, 1), (4, 8, 1), (6, 8, 1)])
    slides = {}
    qprime = fx.vector({2: 1, 7: -1})
    Nq2 = numerator(k[j], qprime)
    for name, (F, O) in gens.items():
        cov = zero(O * K[j] - K[j] * F) and zero(F * G[j] - G[j] * Mat(32, 32, [F[r, c] for r in range(32) for c in range(32)])) if False else zero(O * K[j] - K[j] * F)
        comm_q = F * N[j] - N[j] * O           # slide of S across the line with the q-frame numerator
        comm_q2 = F * Nq2 - Nq2 * O            # with a different reference vector on this line
        # slide defect in the full cut: Tr(X_0 [S,N_1] V_1 X_2 X_3 X_4)
        def loop_with(line_op):
            ops = [N[0] * V[0], line_op * V[1], N[2] * V[2], N[3] * V[3], N[4] * V[4]]
            out_ = ops[0]
            for m in ops[1:]:
                out_ = out_ * m
            return trace(out_)
        slides[name] = dict(RS_covariant=cov, commutes_with_q_numerator=zero(comm_q),
                            commutator_rank_other_reference=rank(comm_q2),
                            slide_defect_full_cut_other_reference=str(loop_with(comm_q2)),
                            trace_other_reference_on_line1=str(loop_with(Nq2)))
    out['slides_line1'] = dict(spinor_sign=sgn, screen_signature=sig, generators=slides)

    # Lie algebra generated by D and C on the 9-dim screen (vector rep restricted to the screen)
    def screen_matrix(pairs):
        M = [[Fraction(0)] * 9 for _ in range(9)]
        for a, b, w in pairs:
            # J_ab on screen coordinates (basis E): e_b -> e_a * |e_b|^2, e_a -> -e_b * |e_a|^2
            M[a][b] += w * sig[b]
            M[b][a] -= w * sig[a]
        return M
    def mm(x, y):
        return [[sum(x[i][l] * y[l][j] for l in range(9)) for j in range(9)] for i in range(9)]
    def br(x, y):
        a, b = mm(x, y), mm(y, x)
        return [[a[i][j] - b[i][j] for j in range(9)] for i in range(9)]
    from A0016_geometry import rref as _rref
    span = [screen_matrix([(0, 1, 1), (2, 3, 2), (4, 5, 3), (6, 7, 5)]),
            screen_matrix([(0, 8, 1), (2, 8, 1), (4, 8, 1), (6, 8, 1)])]
    flat = lambda m: [m[i][j] for i in range(9) for j in range(9)]
    basis = [flat(m) for m in span]
    frontier = span[:]
    while frontier:
        new = []
        for x in frontier:
            for y in span:
                z = br(x, y)
                cand = basis + [flat(z)]
                if len(_rref(cand, 81)[1]) > len(_rref(basis, 81)[1]):
                    basis.append(flat(z)); new.append(z)
        frontier = new
    out['slides_line1']['generated_Lie_dimension_on_screen'] = len(_rref(basis, 81)[1])
    assert out['slides_line1']['generated_Lie_dimension_on_screen'] == 36
    # (6) rank-one cycle 0,61,9,0,4,0: chain-level line 1 against physical projection
    path = [0, 61, 9, 0, 4, 0]
    Lf = [frames[i][0] for i in range(5)]
    Rf = [frames[i][1] for i in range(5)]
    def unit_col(n, s):
        m = Mat(n, 1); m[s, 0] = 1; return m
    def E1(i, s):  # rank-one physical projector on line i, state s, in numerator form
        return Lf[i] * unit_col(128, s) * unit_col(128, s).transpose() * Rf[i]
    def cycle(line_ops):
        ops = [line_ops[i] * V[i] for i in range(5)]
        out_ = ops[0]
        for m in ops[1:]:
            out_ = out_ * m
        return trace(out_)
    base = [E1(i, path[i]) for i in range(5)]
    v0 = cycle(base)
    assert v0 == 403701760
    # chain-level line 1: full gauge-modified numerator; others rank-one physical
    lk = left_kernel_rows(K[1]); kk = kernel_basis(K[1])
    N1p = N[1] + G[1] * (rand_mat(rng, 32, lk.nrows()) * lk) + (kk * rand_mat(rng, kk.ncols(), 32)) * Gt[1]
    chain = cycle([base[0], N1p, base[2], base[3], base[4]])
    phys_sum = cycle([base[0], N[1], base[2], base[3], base[4]])
    rank1_sum = sum((cycle([base[0], E1(1, s), base[2], base[3], base[4]]) for s in range(128)), fmpq(0))
    slide_rank1 = {}
    for name, (F, O) in gens.items():
        slide_rank1[name] = str(cycle([base[0], F * N1p - N1p * O, base[2], base[3], base[4]]))
    out['rank_one_cycle'] = dict(path=path, value=str(v0),
        line1_chain_level_gauge_modified=str(chain), line1_physical_numerator=str(phys_sum),
        line1_sum_over_128_rank_one=str(rank1_sum),
        defect_chain_minus_physical=str(chain - phys_sum),
        slide_defects_chain_level_line1=slide_rank1)

    # (7) neighbouring tree replaced by a chain-homotopic representative:
    #     V_1 -> V_1 + K_1 Z + W K_2 (on-shell-vanishing / Q-exact corner change), all five lines physical.
    Z = rand_mat(rng, 352, 352, -2, 2)
    W = rand_mat(rng, 352, 352, -2, 2)
    V1p = V[1] + K[1] * Z + W * K[2]
    ops = [N[0] * V[0], N[1] * V1p, N[2] * V[2], N[3] * V[3], N[4] * V[4]]
    prod_ = ops[0]
    for m in ops[1:]:
        prod_ = prod_ * m
    tree_full = trace(prod_)
    rank_one_tree = cycle([base[0], base[1], base[2], base[3], base[4]]) if False else None
    ops_r = [base[0] * V[0], base[1] * V1p, base[2] * V[2], base[3] * V[3], base[4] * V[4]]
    pr = ops_r[0]
    for m in ops_r[1:]:
        pr = pr * m
    out['corner_homotopy_change'] = dict(full_trace=str(tree_full), rank_one_cycle=str(trace(pr)),
                                         defect_full=str(tree_full - 16307453952),
                                         defect_rank_one=str(trace(pr) - 403701760))
    assert tree_full == 16307453952 and trace(pr) == 403701760
    print(json.dumps(out, indent=1, default=str))
    return out


if __name__ == '__main__':
    main()
