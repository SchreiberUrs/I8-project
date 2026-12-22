"""Exact homogeneous action dimensions after the metric and form Ward tests.

Carry the physical Weyl and four-form modules and the stationary
vector-spinor module. Bounded CRT gives integers, and the
spin-zero and metric-zero histograms have independent existing answers.
"""
from pathlib import Path
from time import perf_counter
import json
from A0013_ward_independent import field_tables, grid, N, relabel, primes, controls, np
from A0013_pole_dimensions import CASES, stats, D, CAP

ROOT = Path(__file__).resolve().parent
CASES9 = [x for x in CASES if sum(x) >= 4]


def one_prime(prime):
    field, measure, determinant, ghosts = field_tables(prime, physical=True)
    # A field with d derivatives has gauge-image character Sym^(d+1) V times S.
    # The spinorial gauge generator is injective over the polynomial leg ring.
    from A0012_physical_spin11 import primitive
    root = np.array([pow(primitive(N, prime), i, prime) for i in range(N)], dtype=np.int64)
    result = np.zeros(len(CASES9), dtype=np.int64)
    for offset in range(0, len(grid), 1024):
        controls()
        q = slice(offset, offset + 1024)
        base = grid[q].astype(np.int64).T
        degree = np.zeros((D + 2, len(grid[q])), dtype=np.int64)
        degree[0] = 1
        ev = root[np.vstack((np.zeros((1, len(grid[q])), dtype=np.int64), base, -base)) % N]
        for v in ev:
            for d in range(1, len(degree)):
                degree[d] = (degree[d] + v * degree[d-1]) % prime
        field[2, :D+1, q] = (field[2, :D+1, q] + degree[1:] * ghosts[1, q]) % prime
    for offset in range(0, len(grid), 1024):
        controls()
        q = slice(offset, offset + 1024)
        b = len(grid[q])
        raw = [{} for _ in range(3)]
        for k in range(1, CAP + 1):
            for i in range(3):
                val = field[i, :D//k+1][:, relabel[k][q]]
                raw[i][k] = val * ((-1)**(k+1) if i == 2 else 1) % prime
        H, C, S = [stats(ch, prime) for ch in raw]
        conserved = S.copy()
        for j in range(1, 12):
            conserved[:, j:] += (-1)**j * determinant[j, q] * S[:, :D+1-j]
        conserved %= prime
        products = {}
        for i, (h, c, s) in enumerate(CASES9):
            d = D-s//2
            if (c,s) not in products:
                val = np.zeros((d+1,b), dtype=np.int64)
                for j in range(d+1):
                    val[j:] += C[c,j] * conserved[s,:d+1-j]
                products[c,s] = val % prime
            val = (H[h,:d+1] * products[c,s][::-1]).sum(axis=0) % prime
            result[i] += int((val * measure[q] % prime).sum()) % prime
    return result % prime * pow(N**5,-1,prime) % prime


def main():
    start = perf_counter()
    previous = json.loads((ROOT/'A0013-form-ward-counts.json').read_bytes())
    partial = {(h,c,s):v for k,h,c,s,tag,v in previous['rows'] if tag=='action'}
    full = {tuple(row[:3]):row[-1] for row in json.loads((ROOT/'A0013-ward-blocks.json').read_bytes())['rows']}
    # This is an actual subspace of the old mixed stationary complex.
    bound = max(partial[x] for x in CASES9)
    values = np.zeros(len(CASES9),dtype=object)
    mod = 1
    receipts = []
    for p in primes(N):
        t = perf_counter()
        v = one_prime(p)
        for x,a in zip(CASES9,v):
            if x[0]==0: assert a == partial[x]%p
            if x[2]==0: assert a == full[x]%p
        if mod>bound:
            assert (values%p).tolist()==v.tolist()
            extra_prime=p
            break
        values += mod*((v.astype(object)-values)*pow(mod,-1,p)%p)
        mod*=p
        receipts.append([p,perf_counter()-t])
    for x,v in zip(CASES9,values):
        assert full[x]<=v<=partial[x]
    totals = {k:sum(int(a) for x,a in zip(CASES9,values) if sum(x)==k) for k in range(4,10)}
    print(json.dumps(dict(module='W_H tensor W_C tensor M_psi with statistics and conservation',
       rows=[[*x,int(v)] for x,v in zip(CASES9,values)], totals=totals,
       conditional_live_support=1+11+737+sum(totals.values()), grid=N,
       mathematical_bound=bound, modulus=str(mod), extra_prime=extra_prime,
       primes_and_seconds=receipts, seconds=perf_counter()-start),indent=2))

if __name__=='__main__':
    main()
