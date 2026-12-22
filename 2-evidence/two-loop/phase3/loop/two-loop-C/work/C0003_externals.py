"""C3.3(i) (track C): theta-expanded representatives for all external legs of the rank-one-cycle pentagon.

For every cut line j = 0..4 of A's native pentagon (momenta from physical_gravitino_cut.momenta, reference q):
A's 128 screen gravitino states -> U = C_{lambda lambda lambda} (C0003_superfields engine); on-shell checks;
injectivity (rank 128 of psi -> U_4 on random (lambda, theta) samples, mod P); Q-closure through theta^(NMAX+1)
for a random combination of the 128 states (mod both primes).  Flux externals and the lambda^2 gauge parameter
are in C0003_superfields.main() (f).  Exact modular arithmetic; randomised points (Schwartz-Zippel).
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import itertools
import json
import time
import numpy as np
import C0003_superfields as SF
from flint import nmod_mat


def main(nmax=7):
    t0 = time.time()
    rng = np.random.default_rng(202611203)
    fx, p, k = SF.line_momenta()
    q = fx.vector({2: 1, 7: 1})
    out = []
    for j in range(5):
        klow = SF.S * np.array(k[j], dtype=np.int64)
        psi128 = SF.screen_states(k[j], q)
        oc = SF.onshell_checks(psi128, klow)
        cs = (SF.build_KT(klow), SF.build_KR(klow))
        P = SF.PRIMES[0]
        rows = []
        while len(rows) < 150:
            lam = SF.randpure(rng)
            slots = [rng.integers(-6, 7, 32) for _ in range(6)]
            E = SF.Engine(P, lam, slots, klow, sQ=-1, consts=cs, psi=psi128)
            for sub in itertools.combinations(range(6), 4):
                rows.append([int(x) for x in E.U(list(sub))])
        rank = nmod_mat(rows, P).rank()
        mix = rng.integers(-4, 5, (128, 2))
        psi = np.einsum('ajs,sB->ajB', psi128, mix)
        clo = {}
        for P in SF.PRIMES:
            lam = SF.randpure(rng)
            slots = [lam] + [rng.integers(-6, 7, 32) for _ in range(nmax)]
            E = SF.Engine(P, lam, slots, klow, sQ=-1, consts=cs, psi=psi)
            clo[str(P)] = [not np.any(E.closure_defect(0, list(range(1, n + 1)))[0]) for n in range(1, nmax + 1)]
        out.append(dict(line=j, k=list(map(int, k[j])), onshell=oc, rank_psi_to_U4=rank, samples=len(rows),
                        closure_through_theta=nmax + 1, closure=clo, all_ok=bool(rank == 128 and all(all(v) for v in clo.values())
                                                                                and all(oc.values()))))
        print('line', j, out[-1]['all_ok'], round(time.time() - t0, 1), flush=True)
    return dict(lines=out, runtime_s=round(time.time() - t0, 1))


if __name__ == '__main__':
    res = main()
    print(json.dumps(res, indent=1))
    json.dump(res, open('C0003-externals.json', 'w'), indent=1)
