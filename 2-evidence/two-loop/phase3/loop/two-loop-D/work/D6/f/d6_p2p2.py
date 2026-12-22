"""Track D, INSTR-D-0006 (D6.1, [P2P2]): reference tau-space evaluator for the doubly crossed piece
   [P2P2] = tr[P2_x S_B P2_y S_A],   P2 block (mu, nu) = gL^nu Y gR^mu   (gL, gR in {Gamma, H Gamma}; vertex terms as d6_fast._terms)
          = sum_{mu nu rho sig} core( SA = gR(y)^rho S_A^{sig mu} gL(x)^nu ,  SB = gR(x)^mu S_B^{nu rho} gL(y)^sig ),
with the full 352-dim lines S_A, S_B (d5_core.line_full) in tau-space (121 blocks x 1024) and the C-line kernel
core = sum_{t,u} c_t c_u tr[F4(R_t SB L_u) R_u SA L_t] (d6_tau.TauC.core).  The four-index sum is materialised
(11^4 x 1024 tau-vectors per point and side), so this is a validation / cost-measurement tool, not a generator.
Validation: [P2P2] = 2^(1 + nC) brute(a = 0, b = 1) (d5_core.brute, direct 352-dim evaluation; P = a P1 - b P2).
Run: python3 -B d6_p2p2.py   (a few graphs, one or two points each; prints agreement and the time per point)"""
import numpy as np, time
import d6_fast as F
NS = F.__dict__
_gl, _gr, getT, _terms = F._gl, F._gr, F.getT, F._terms
DIM = 11
def fast_p2p2_tau(G, g, pts):
    p = G.p; B = len(pts); T = getT(p)
    ins, segA, segB, segC = NS['build'](g); MAP = NS['family_map'](segA + segB + segC); mom = NS['kin'](pts, MAP)
    hx = ins['x'][0] if ins['x'] else None; hy = ins['y'][0] if ins['y'] else None
    xo, yo = _terms(G, mom, ins, segC, hx, hy, B)
    SAf = NS['line_full'](G, mom, segA, ins['A']); SBf = NS['line_full'](G, mom, segB, ins['B'])        # (B, 352, 352)
    blk = lambda M: np.ascontiguousarray(np.mod(M, p).reshape(B, DIM, 32, DIM, 32).transpose(1, 3, 0, 2, 4))  # (row idx, col idx, B, 32, 32)
    tA = T.tau(blk(SAf)); tB = T.tau(blk(SBf))                    # tA[sig, mu], tB[nu, rho]: (11, 11, B, 1024)
    val = np.zeros(B, dtype=np.int64)
    for L, gLx, gRx in xo:
        for R, gLy, gRy in yo:
            # SB[mu, sig, nu, rho] = gRx^mu S_B^{nu rho} gLy^sig
            SB = np.stack([np.stack([_gr(T, G, _gl(T, G, tB, gRx, mu), gLy, sg) for sg in range(DIM)]) for mu in range(DIM)])
            # SA[mu, sig, nu, rho] = gRy^rho S_A^{sig mu} gLx^nu
            X = np.stack([np.stack([_gl(T, G, _gr(T, G, tA, gLx, nu), gRy, rh) for rh in range(DIM)]) for nu in range(DIM)])  # [nu, rho, sig, mu]
            SA = np.ascontiguousarray(X.transpose(3, 2, 0, 1, 4, 5)); del X
            SA = SA.reshape(-1, B, 1024); SB = SB.reshape(-1, B, 1024)
            for r in R:                                   # one y-side term at a time (memory: 11^4 x 1024 int64 = 120 MB per stack and point)
                v = T.core(SA, SB, L, [r])
                val = np.mod(val + np.mod(np.asarray(v).sum(axis=0), p), p)
    return val
if __name__ == '__main__':
    H, ms = NS['case_H2']('gauge1'); G = NS['Grav'](1048573, H, ms); rng = np.random.default_rng(23); ok = True
    for g, npt in [(('A', 'B', None), 2), (('x', 'y', None), 1), (('A', 'C', None), 1), (('C', 'x', None), 1)]:
        ins = NS['build'](g)[0]; nC = len(ins['C'])
        pts = rng.integers(-4, 5, (npt, 9))
        t0 = time.time(); f = fast_p2p2_tau(G, g, pts); t1 = time.time()
        b = np.array([int(NS['brute'](G, g, pts[i:i+1], a=0, b=1)[0]) for i in range(npt)], dtype=object); t2 = time.time()
        ref = np.array([(2**(1 + nC)*int(x)) % G.p for x in b], dtype=object)
        same = all(int(f[i]) % G.p == ref[i] for i in range(npt)); ok &= same
        xo, yo = _terms(G, NS['kin'](pts, NS['family_map'](sum(NS['build'](g)[1:], []))), ins, NS['build'](g)[3],
                        ins['x'][0] if ins['x'] else None, ins['y'][0] if ins['y'] else None, npt)
        npairs = sum(len(L)*len(R) for L, _, _ in xo for R, _, _ in yo)
        print(g, 'nC', nC, '[P2P2] tau == 2^(1+nC) brute(a=0,b=1):', same, ' tau %.1fs/pt  brute %.1fs/pt  C-kernel term pairs %d' % ((t1 - t0)/npt, (t2 - t1)/npt, npairs), flush=True)
    print('ALL AGREE' if ok else 'MISMATCH')
