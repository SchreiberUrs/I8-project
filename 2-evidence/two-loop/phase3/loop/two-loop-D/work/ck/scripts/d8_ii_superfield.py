"""Track D, D8.2 (ii) at r^1 on a superfield: {Q, b^3} = box b^2 at order r^1 reduces (b0^2 = 0, so (b^3)_0 = 0) to
{q, (b^3)_1} = kappa(V) (b^2)_1 with (b^2)_1 = r D_W, (b^3)_1 = b0 (b^2)_1 = -r D_V D_W, kappa(V) = (lambda g V) = -1/2 k^2.
On C's on-shell external superfield U (C0005_bcheck.BAction, C0005_bb.superfield_check's set-up), with q = D_lambda:
    q(D_V D_W U) - D_V D_W (q U)  ==  kappa(V) D_W U       on theta-component subsets S of size 2 and 4,
plus the control that D_W U != 0 (so the identity is not 0 = 0).  W = 2 A_a g V + (u.d_lambda)V (CK b1, slot 0).
python3 -B d8_ii_superfield.py [seed]"""
import os, sys, json, itertools, time
sys.path.insert(0, os.getcwd())
import numpy as np
from C0004_bghost import *
from C0005_bb import b0_vec_at
from C0005_bcheck import BAction

if __name__ == '__main__':
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    nbase = 4
    t0 = time.time()
    ba = BAction(seed, nbase, nr=1)
    st, pt = ba.st, ba.pt
    V = ba.b0_D()
    A, u = ba.b1_ops([0])
    Aa = (A - A.T) * inv(2) % P
    gV = (-pt.CGk).dot(V) % P
    N, eta = b0_vec_at(pt.lam, pt.Ml, pt.k)
    Nu, _ = b0_vec_at(u, pt.Ml, pt.k)
    deta = 2 * int(np.sum(bil(pt.lam, u, 2) * pt.Ml) % P) % P
    ie = inv(eta)
    dV = (Nu * ie - deta * ie % P * ie % P * N) % P
    W = (2 * Aa.dot(gV) + dV) % P
    lam = pt.lam % P
    kV = int(lam.dot(gV) % P)
    kW = int(lam.dot((-pt.CGk) % P).dot(W) % P)
    ksq = int(sum(int(pt.k[a]) * int(pt.kup[a]) for a in AX) % P)
    U = st.U
    res = []
    for S in [list(c) for n in (2, 4) for c in itertools.combinations(range(nbase), n)]:
        lhs1 = st.D(lam, S, lambda T: st.D(V, T, lambda T2: st.D(W, T2, U)))
        lhs2 = st.D(V, S, lambda T: st.D(W, T, lambda T2: st.D(lam, T2, U)))
        dW = st.D(W, S, U)
        res.append(dict(S=S, lhs=int((lhs1 - lhs2) % P), rhs=int(kV * dW % P), equal=((lhs1 - lhs2 - kV * dW) % P == 0), D_W_U=int(dW)))
    out = dict(prime=P, seed=seed, kappaV=rat(kV), kappaV_over_ksq=rat(kV * inv(ksq) % P) if ksq else None, kappaW=kW,
               all_equal=all(r['equal'] for r in res), any_DWU_nonzero=any(r['D_W_U'] for r in res), subsets=res,
               seconds=round(time.time() - t0, 1))
    print(json.dumps({k: v for k, v in out.items() if k != 'subsets'}), flush=True)
    json.dump(out, open(os.environ.get('OUT', 'd8_ii_superfield.json'), 'w'), indent=1)
