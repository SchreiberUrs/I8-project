"""Three Lorentz bridges between seven-row factors and one between five-row factors."""
from itertools import product
from pathlib import Path
import json
import random
import numpy as np
from geometric_trace_map import rr
from seven_fiveplane_boundary import det, K
from seven_gram_two_triples import P, fixture
from seven_gram_crossed_cartan import pm, exterior_row, reduce
from seven_gram_symmetric_cartan import base_indices, perm_indices
from seven_gram_angular_two_hook import extend_flag
from seven_gram_hook_three_split import left


def tensors(L,flag):
    d7,d5 = exterior_row(flag),exterior_row(flag[:5])
    O = np.array(K.J4,dtype=np.int32)
    A = np.zeros((len(pm),4,4,4),dtype=np.int32)
    B = np.zeros((len(pm),4),dtype=np.int32)
    for s,t,u in product((0,1),repeat=3):
        ix,sign = left(s,t,u)
        x,y,z = [L[:,2*pm[:,i]+1-j].T for i,j in zip((2,3,4),(s,t,u))]
        slots = (x[:,:,None]*y[:,None,:]%P)[:,:,:,None]*z[:,None,None,:]%P
        A += (slots*((-1)**(s+t+u)*sign*d7[ix])[:,None,None,None]%P).astype(np.int32)
    for s in (0,1):
        ix,sign = base_indices(0,1,2,s)
        B += (((-1)**s*sign*d5[ix])[:,None]*L[:,2*pm[:,2]+1-s].T%P).astype(np.int32)
    A,B = A%P,B%P
    dual = np.einsum('ia,jb,kc,pabc->pijk',O,O,O,A,optimize=True)%P
    return tuple(v.astype(np.int16) for v in (A.reshape(-1,64),dual.reshape(-1,64),B,B@O.T%P))


def run():
    root = Path(__file__).parent
    prev = json.loads((root/'seven-gram-hook-epsilon.json').read_text())
    seeds = json.loads((root/'seven-gram-angular-two-hook.json').read_text())['seeds']
    frames = [fixture(s,True) for s in seeds]
    X,Y,U,V = map(np.array,zip(*(tensors(f[2],extend_flag(f[3],s)) for f,s in zip(frames,seeds))))
    perms = perm_indices()
    rng = random.Random(989922)
    cols = list(np.array(prev['matrix']).T)
    init = len(cols)
    basis,patterns = {},[]
    assert all(reduce(v,basis) for v in cols)
    singles = []
    for _ in range(20):
        s = rng.sample(range(7),7)
        singles.append((s,(np.einsum('fpi,fpi->fp',U,V[:,perms(s)],dtype=np.int32)%P).astype(np.int16)))
    for batch in range(100):
        a = rng.sample(range(7),7)
        pair = np.einsum('fpi,fpi->fp',X,Y[:,perms(a)],dtype=np.int32)%P
        for _ in range(35):
            b,single = rng.choice(singles)
            seq = rng.sample(range(7),7)
            val = (pair*single[:,perms(seq)]).sum(axis=1)%P
            if reduce(val,basis):
                cols.append(val)
                patterns.append((a,b,seq))
            if len(cols)==232:
                break
        if batch in (0,10,45,99) or len(cols)==232:
            mat = np.array(cols).T
            _,ix,rs = rr(mat,P)
            minor = int(det(mat[rs][:,ix]))
            assert len(ix)==len(cols) and minor
            print('four hook bridges',len(ix),minor,batch,flush=True)
            (root/'seven-gram-hook-four-bridges.json').write_text(json.dumps(dict(
                previous_rank=init,patterns=patterns,matrix=mat.tolist(),rows=list(map(int,rs)),
                cols=list(map(int,ix)),minor=minor)))
        if len(cols)==232:
            return


if __name__=='__main__':
    run()
