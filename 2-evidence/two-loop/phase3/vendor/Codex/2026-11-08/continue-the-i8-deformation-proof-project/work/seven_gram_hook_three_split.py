"""Hook covariants with two Lorentz slots on the seven-row determinant."""
from functools import cache
from itertools import product
from pathlib import Path
import json
import random
import numpy as np
from geometric_trace_map import rr
from seven_fiveplane_boundary import det, emap, K
from seven_gram_two_triples import P, fixture
from seven_gram_crossed_cartan import pm, exterior_row, reduce
from seven_gram_symmetric_cartan import indexed, base_indices, perm_indices
from seven_gram_angular_two_hook import extend_flag
from seven_gram_hook_bridges import tensor


@cache
def left(s,t,u):
    a,b,c,d,e = pm[:,:5].T
    return indexed((2*a,2*a+1,2*b,2*b+1,2*c+s,2*d+t,2*e+u))


def triple_tensor(L,flag,ends):
    d7,d5 = exterior_row(flag),exterior_row(flag[:5])
    val = np.zeros((len(pm),4,4),dtype=np.int32)
    for s,t,u in product((0,1),repeat=3):
        ix,sign = left(s,t,u)
        jx,phase = base_indices(*ends,4,1-u)
        coef = ((-1)**(s+t+u)*sign*phase*d7[ix]*d5[jx])%P
        x = L[:,2*pm[:,2]+1-s].T
        y = L[:,2*pm[:,3]+1-t].T
        val += ((x[:,:,None]*y[:,None,:]%P)*coef[:,None,None]%P).astype(np.int32)
    return (val%P).astype(np.int16)


def run():
    root = Path(__file__).parent
    prev = json.loads((root/'seven-gram-hook-overlap.json').read_text())
    seeds = json.loads((root/'seven-gram-angular-two-hook.json').read_text())['seeds']
    frames = [fixture(s,True) for s in seeds]
    flags = [extend_flag(f[3],s) for f,s in zip(frames,seeds)]
    masses = np.array([f[0] for f in frames],dtype=np.int16)
    ms = [masses[:,emap[:,i]] for i in range(21)]
    perms = perm_indices()
    O = np.array(K.J4,dtype=np.int32)
    rng = random.Random(127812)
    cols = list(np.array(prev['matrix']).T)
    init = len(cols)
    basis,patterns = {},[]
    assert all(reduce(v,basis) for v in cols)
    for e,f in (((0,5),(0,4,6)),((5,6),(0,4,6)),((0,5),(1,5)),((0,2),(1,5)),((0,5),(0,2))):
        x = np.array([triple_tensor(frame[2],z,e) for frame,z in zip(frames,flags)])
        fn = tensor if len(f)==3 else triple_tensor
        y = np.array([fn(frame[2],z,f) for frame,z in zip(frames,flags)])
        X = x.reshape(len(frames),len(pm),16)
        Y = ((O@y@O.T)%P).astype(np.int16).reshape(X.shape)
        for batch in range(90):
            seq = rng.sample(range(7),7)
            q = perms(seq)
            C = np.einsum('fpi,fpi->fp',X,Y[:,q],dtype=np.int32)%P
            for i in rng.sample(range(21),21):
                val = (C*ms[i]).sum(axis=1)%P
                if reduce(val,basis):
                    cols.append(val)
                    patterns.append((e,f,seq,i))
                if len(cols)==232:
                    break
            if batch in (0,16,89) or len(cols)==232:
                mat = np.array(cols).T
                _,ix,rows = rr(mat,P)
                minor = int(det(mat[rows][:,ix]))
                assert len(ix)==len(cols) and minor
                print('hook three split',len(ix),minor,e,f,batch,flush=True)
                (root/'seven-gram-hook-three-split.json').write_text(json.dumps(dict(
                    previous_rank=init,patterns=patterns,matrix=mat.tolist(),rows=list(map(int,rows)),
                    cols=list(map(int,ix)),minor=minor)))
            if len(cols)==232:
                return


if __name__=='__main__':
    run()
