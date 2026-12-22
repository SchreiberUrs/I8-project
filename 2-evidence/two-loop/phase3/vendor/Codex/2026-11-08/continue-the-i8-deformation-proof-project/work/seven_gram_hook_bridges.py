"""Interchiral contractions for the common (4,2,2) Cartan coefficient."""
from functools import cache
from itertools import product
from pathlib import Path
import json
import random
import sys
import numpy as np
from geometric_trace_map import rr
from seven_fiveplane_boundary import det, emap, K
from seven_gram_chiral_recoupling import chiral_basis, theta_read, label_maps
from seven_gram_two_triples import P, fixture
from seven_gram_crossed_cartan import pm, exterior_row, reduce
from seven_gram_symmetric_cartan import base_indices, perm_indices
from seven_gram_angular_two_hook import extend_flag, slots


def tensor(L, flag, small):
    a,b,d = small
    d7, d5 = exterior_row(flag), exterior_row(flag[:5])
    val = np.zeros((len(pm),4,4), dtype=np.int32)
    for s,t in product((0,1), repeat=2):
        ix,phase = slots(s)
        jx,sign = base_indices(a,b,d,t)
        coef = ((-1)**(s+t)*phase*sign*d7[ix]*d5[jx]) % P
        x = L[:,2*pm[:,3]+1-s].T
        y = L[:,2*pm[:,d]+1-t].T
        val += ((x[:,:,None]*y[:,None,:] % P)*coef[:,None,None] % P).astype(np.int32)
    return (val % P).astype(np.int16)


def run(extended=False):
    root = Path(__file__).parent
    prev = json.loads((root/'seven-gram-angular-two-hook.json').read_text())
    W,H = chiral_basis('square')
    S,M = label_maps(W, 1)
    couplings = []
    for k in ('8','12'):
        mask,hook,_ = prev['reads'][k]
        square = (theta_read(W,H,mask,S)[0]+theta_read(S,H,mask,W)[0]
                  -2*theta_read(M,H,mask)[0]) % P
        couplings.append([hook,square])
    cross = det(np.array(couplings))
    assert cross == 378
    seeds = prev['seeds']
    frames = [fixture(seed, True) for seed in seeds]
    flags = [extend_flag(f[3], seed) for f,seed in zip(frames,seeds)]
    masses = np.array([f[0] for f in frames], dtype=np.int16)
    mass = [masses[:,emap[:,i]] for i in range(21)]
    perms = perm_indices()
    rng = random.Random(724792)
    result = 'seven-gram-hook-overlap.json' if extended else 'seven-gram-hook-bridges.json'
    previous = json.loads((root/'seven-gram-hook-bridges.json').read_text()) if extended else prev
    columns = list(np.array(previous['matrix']).T)
    pivots, patterns = {}, []
    assert all(reduce(col,pivots) for col in columns)
    O = np.array(K.J4, dtype=np.int32)
    def compute(small):
        return np.array([tensor(f[2],z,small) for f,z in zip(frames,flags)])
    base = (0,4,6) if extended else (4,5,6)
    x = compute(base)
    X = x.reshape(len(frames),len(pm),16)
    def save():
        mat = np.array(columns).T
        _,ix,rows = rr(mat,P)
        minor = int(det(mat[rows][:,ix]))
        assert minor and len(ix)==len(columns)
        print('hook bridge rank',len(ix),'minor',minor,'type',small,'batch',batch,flush=True)
        (root/result).write_text(json.dumps(dict(
            base=base, previous_rank=len(previous['cols']),couplings=couplings,
            coupling_minor=cross, patterns=patterns, matrix=mat.tolist(),
            rows=list(map(int,rows)), cols=list(map(int,ix)), minor=minor)))
    for small in (base,(0,4,6),(0,4,1),(0,1,4),(3,4,5),(3,4,1),(0,1,2)):
        y = x if small==base else compute(small)
        Y = ((O@y@O.T)%P).astype(np.int16).reshape(X.shape)
        for batch in range(65 if extended else 150):
            seq = rng.sample(range(7),7)
            q = perms(seq)
            same = not extended or batch%2==0
            rem = Y if same else Y.reshape(y.shape).swapaxes(-1,-2).reshape(X.shape)
            coeff = np.einsum('fpi,fpi->fp',X,rem[:,q],dtype=np.int32) % P
            for i in rng.sample(range(21),21):
                val = (coeff*mass[i]).sum(axis=1) % P
                if reduce(val,pivots):
                    columns.append(val)
                    patterns.append((small,seq,i,same))
                if len(columns)==232:
                    break
            if batch in (0,15,64,75,149) or len(columns)==232:
                save()
            if len(columns)==232:
                return


if __name__=='__main__':
    run('extended' in sys.argv)
