"""C3.2 (track C): high-order Q-closure of the gravitino representative (one random combination of A's 128 line-1
states), U = C_{lambda lambda lambda} through theta^(N+1), mod one prime; records cost per order.
Usage: python C0003_highorder.py N prime_index   (defaults 13, 0).  Exact modular arithmetic at random points.
"""
import os as _os, sys
sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import json
import time
import numpy as np
import C0003_superfields as SF


def main(N=13, pidx=0):
    t0 = time.time()
    fx, p, k = SF.line_momenta()
    q = fx.vector({2: 1, 7: 1})
    klow = SF.S * np.array(k[1], dtype=np.int64)
    cs = (SF.build_KT(klow), SF.build_KR(klow))
    psi128 = SF.screen_states(k[1], q)
    rng = np.random.default_rng(1313)
    mix = rng.integers(-4, 5, (128, 1))
    psi = np.einsum('ajs,sB->ajB', psi128, mix)
    lam = SF.randpure(rng)
    slots = [lam] + [rng.integers(-6, 7, 32) for _ in range(N)]
    P = SF.PRIMES[pidx]
    E = SF.Engine(P, lam, slots, klow, sQ=-1, consts=cs, psi=psi)
    rows = []
    for n in range(1, N + 1):
        d, a, _ = E.closure_defect(0, list(range(1, n + 1)))
        rows.append(dict(n=n, theta_order_of_U=n + 1, defect_zero=not np.any(d), Q0_part_nonzero=bool(np.any(a)),
                         elapsed_s=round(time.time() - t0, 1)))
        print(rows[-1], flush=True)
    return dict(prime=P, N=N, rows=rows, all_closed=all(r['defect_zero'] for r in rows))


if __name__ == '__main__':
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 13
    pidx = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    res = main(N, pidx)
    json.dump(res, open('C0003-highorder.json', 'w'), indent=1)
