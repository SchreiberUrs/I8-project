"""Cartan read of the (2,1,1) chiral contact at the full five-span."""
from functools import cache
from itertools import combinations, product
from pathlib import Path
import json
import random
import numpy as np
from geometric_trace_map import rr
from seven_fiveplane_boundary import det, emap, ker, K
from seven_gram_chiral_recoupling import chiral_basis, theta_read
from seven_gram_two_triples import P, fixture
from seven_gram_crossed_cartan import pm, exterior_row, reduce
from seven_gram_symmetric_cartan import indexed, base_indices, perm_indices


def fibre():
    basis, pairing = chiral_basis('hook')
    reads = {}
    for k in (1, 2):
        groups = []
        for count in (2+k, 2+k, k, k):
            options = []
            for indices in combinations(range(6), count):
                if 0 not in indices or 3 in indices:
                    continue
                weight = tuple(int(i in indices)-int(i+3 in indices) for i in (1,2))
                options.append((indices, weight))
            groups.append(options)
        for choices in product(*groups):
            if any(sum(q[1][i] for q in choices) != 2 for i in range(2)):
                continue
            mask = sum(1 << (4*h+s) for s, q in enumerate(choices) for h in q[0])
            value, terms = theta_read(basis, pairing, mask)
            if value:
                reads[2*2+4*k] = (mask, value, terms)
                break
    return reads


def extend_flag(z, seed):
    rng = np.random.default_rng(seed+240197)
    form = np.kron(np.eye(7, dtype=np.int64), K.J2)
    space = ker(z@form)
    row = rng.integers(0, P, len(space))@space % P
    flag = np.vstack((z, row))
    assert len(ker(flag)) == 7 and not np.any(flag@form@flag.T % P)
    return flag


@cache
def slots(s):
    cols = [2*pm[:,j]+a for j in (0,1,2) for a in (0,1)]
    return indexed((*cols, 2*pm[:,3]+s))


def scalars(z):
    d7, d5 = exterior_row(z), exterior_row(z[:5])
    out = []
    for a,b in ((4,5), (0,4), (0,1)):
        value = 0
        for s in (0,1):
            ix, phase = slots(s)
            jx, sign = base_indices(a,b,3,1-s)
            value = value + (-1)**s*phase*sign*d7[ix]*d5[jx]
        out.append((value % P).astype(np.int16))
    return out


def run():
    root = Path(__file__).parent
    reads = fibre()
    print('fibre', reads, flush=True)
    assert len(reads) == 2
    frames, seeds = [], []
    for seed in range(7991, 8400):
        sample = fixture(seed, True)
        if sample is not None:
            frames.append(sample)
            seeds.append(seed)
        if len(seeds) == 242:
            break
    flags = [extend_flag(s[3], seed) for s,seed in zip(frames,seeds)]
    scal = np.stack([scalars(z) for z in flags], axis=1)
    masses = np.array([s[0] for s in frames], dtype=np.int16)
    mass = [masses[:,emap[:,i]] for i in range(21)]
    perms = perm_indices()
    rng = random.Random(980281)
    pivots, columns, patterns = {}, [], []
    def save():
        mat = np.array(columns).T
        _, cols, rows = rr(mat, P)
        minor = int(det(mat[rows][:, cols]))
        assert minor and len(cols) == len(columns)
        print('hook Cartan rank', len(cols), 'minor', minor, 'batch', batch, flush=True)
        (root/'seven-gram-angular-two-hook.json').write_text(json.dumps(dict(
            seeds=seeds, reads=reads, patterns=patterns, matrix=mat.tolist(),
            rows=list(map(int,rows)), cols=list(map(int,cols)), minor=minor)))
    for batch in range(150):
        a,b = rng.choices(range(3), k=2)
        seq = rng.sample(range(7), 7)
        coeff = scal[a].astype(np.int32)*scal[b][:,perms(seq)] % P
        for trial in range(24):
            i,j = rng.choices(range(21), k=2)
            value = ((coeff*mass[i] % P)*mass[j]).sum(axis=1) % P
            if reduce(value, pivots):
                columns.append(value)
                patterns.append((a,b,seq,i,j))
            if len(columns) == 232:
                break
        if batch % 15 == 0 and columns:
            save()
        if len(columns) == 232:
            break
    save()


if __name__ == '__main__':
    run()
