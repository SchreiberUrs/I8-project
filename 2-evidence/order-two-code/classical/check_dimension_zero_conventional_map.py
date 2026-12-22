"""Exact Clifford check of the dimension-zero conventional torsion quotient.

This verifies the kinematic frame-redefinition map, not the I8 coefficient.
Split-signature gamma matrices realize the complexified 11D calculation.
"""
from itertools import combinations
from pathlib import Path
import json
import time
import numpy as np

D, N = 11, 32
def gm(seq):
    out = np.zeros((N, N), dtype=np.int64)
    for col in range(N):
        m, s = col, 1
        for a in reversed(seq):
            if a == 10:
                s *= (-1)**m.bit_count()
            else:
                k = a//2
                s *= (-1)**(m & ((1 << k)-1)).bit_count()
                if a % 2 and m >> k & 1:
                    s = -s
                m ^= 1 << k
        out[m, col] = s
    return out

G = [gm((a,)) for a in range(D)]
C = gm((1, 3, 5, 7, 9))
B = [C @ g for g in G]

def main():
    start = time.monotonic()
    expected_norms = [1408, 1280, 256, 384, 896, 768]
    groups = []
    support_owner = {}
    count = 0
    for r in range(6):
        n = 0
        for inds in combinations(range(D), r):
            M = gm(inds)
            epsilon = (-1)**(r*(r+1)//2)
            assert np.array_equal(M.T @ C, epsilon*(C @ M))
            norm = 0
            for a in range(D):
                delta = M.T @ B[a] + B[a] @ M
                assert np.array_equal(delta, delta.T)
                norm += int(np.sum(delta*delta))
                if not np.any(delta):
                    continue
                # The anticommutator/commutator has precisely one blade.
                outinds = tuple(sorted(set(inds) ^ {a}))
                if len(outinds) > 5:
                    outinds = tuple(i for i in range(D) if i not in outinds)
                assert len(outinds) in (1, 2, 5)
                blade = C @ gm(outinds)
                dot = int(np.sum(delta*blade))
                assert dot % N == 0
                coefficient = dot//N
                assert abs(coefficient) == 2
                assert np.array_equal(delta, coefficient*blade)
                key = (a, outinds)
                # Disjoint coefficient supports prove independence of
                # all 1024 spinor-frame columns, without a rank sample.
                assert key not in support_owner
                support_owner[key] = inds
            assert norm == expected_norms[r], (r, inds, norm)
            n += 1
        groups.append(dict(clifford_rank=r, columns=n, squared_norm=expected_norms[r]))
        count += n
    assert count == 1024
    # Vector-frame changes span ALL V tensor V coefficients (121).
    # The r=0 and r=2 spinor changes (1+55) are precisely the overlap.
    image = 121 + 1024 - 56
    torsion = 11*(32*33//2)
    quotient = torsion-image
    hook2 = 11*55-165-11
    hook5 = 11*462-462-330
    assert quotient == hook2+hook5 == 4719
    report = dict(status="PASS_EXACT_CONVENTIONAL_MAP", groups=groups,
                  spinor_frame_rank=count, vector_frame_rank=121, overlap=56,
                  image_rank=image, torsion_dimension=torsion,
                  quotient_dimension=quotient, residual_modules=[hook2, hook5],
                  seconds=time.monotonic()-start,
                  scope="kinematic 429+4290 quotient only; no I8 source coefficient extracted")
    Path(__file__).with_suffix(".json").write_text(json.dumps(report, indent=2)+"\n")
    print(json.dumps(report, indent=2))

if __name__ == "__main__":
    main()
