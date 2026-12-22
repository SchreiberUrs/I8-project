"""G3b audit (G3b.3): independent recount of NOTE-A-0013-6's Gram-support table.
At action arity n the Gram variables are g_ij (i<=j) between the n slots. Formal monomials through degree 10:
C(N+10,10), N=n(n+1)/2. Candidates: degree <= 10-n and every factor touches a set T of at most two slots
(diagonal factors g_ii need i in T), because p_J.p_K = z(a_J b_K + b_J a_K) with at most two nonzero b_J.
Usage: python3 -B g3b_gram_filter.py <out.json>
"""
import sys, json
from itertools import combinations, combinations_with_replacement
from math import comb
claimed_total = {4: 184756, 5: 3268760, 6: 44352165, 7: 472733756, 8: 4076350421, 9: 29248649430}
claimed_cand = {4: 5927, 5: 10571, 6: 9150, 7: 3830, 8: 703, 9: 46}
res = {}
for n in range(4, 10):
    vars_ = [(i, j) for i in range(n) for j in range(i, n)]
    N = len(vars_)
    covers = [set(T) for k in (0, 1, 2) for T in combinations(range(n), k)]
    cnt = 0
    for d in range(0, 10 - n + 1):
        for mono in combinations_with_replacement(vars_, d):
            fs = set(mono)
            if any(all((i in T or j in T) if i != j else (i in T) for (i, j) in fs) for T in covers):
                cnt += 1
    res[n] = dict(formal_total=comb(N + 10, 10), formal_claimed=claimed_total[n], candidates=cnt, candidates_claimed=claimed_cand[n],
                  agree=(comb(N + 10, 10) == claimed_total[n] and cnt == claimed_cand[n]))
json.dump(res, open(sys.argv[1], 'w'), indent=1)
print(json.dumps(res))
