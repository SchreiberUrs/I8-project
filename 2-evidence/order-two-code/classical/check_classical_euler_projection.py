"""Exact constant Clifford left inverse in the classical Euler bridge.

This checks projection ranks; the variational argument is in the note.
"""
from itertools import combinations
from pathlib import Path
import json
import numpy as np
from check_dimension_zero_conventional_map import gm

def main():
    labels = [(a,) for a in range(11)] + list(combinations(range(11), 2))
    matrices = np.stack([gm(label).reshape(-1) for label in labels])
    gram = matrices @ matrices.T
    assert np.array_equal(gram, 32*np.eye(66, dtype=np.int64))
    # A transpose represents the signature-adjusted trace dual. Thus
    # (1/32) Tr(M_i^T M_j)=delta_ij over Q, not just modulo a prime.
    result = dict(status='PASS_EXACT', rank_one=11, rank_two=55,
                  total_rank=66, dual_denominator=32,
                  scope='Clifford projection in the full classical Euler bridge only')
    Path(__file__).with_suffix('.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))

if __name__ == '__main__':
    main()
