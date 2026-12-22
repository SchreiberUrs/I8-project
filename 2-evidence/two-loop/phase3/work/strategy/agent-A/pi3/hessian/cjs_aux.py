"""Derivative-free Q-shifted CJS minimal BV sector, original frame variables.

Indices l0..l4 (annihilators, anti-holomorphic), z0..z4 (creators,
holomorphic), t. Metric pairs l_i with z_i with coefficient 1. Exact
integer matrices with separately documented nonzero row/block factors.
"""
from functools import lru_cache
from itertools import combinations
from math import factorial, prod
from pathlib import Path
from time import process_time
import json
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[4]
try:
    from flint import fmpq_mat as Rat
except ImportError:
    sys.path.insert(0, str(PROJECT / "work/order2-explicit/runtime-local"))
    from flint import fmpq_mat as Rat

N = 11
AX = range(N)
PAIRS = list(combinations(AX,2))
TRIPLES = list(combinations(AX,3))
DUAL = [5,6,7,8,9,0,1,2,3,4,10]
I32 = np.eye(32,dtype=np.int64)
def sign(n):
    return 1-2*(n%2)

def check_stop():
    owner = HERE.parents[1]
    if any((p/"STOP").exists() for p in [owner,owner.parent]):
        raise SystemExit("STOP")

def wedge(a,b):
    if a & b: return 0
    return sign(sum((b & ((1<<j)-1)).bit_count() for j in range(5) if a>>j&1))

G = np.zeros((11,32,32),dtype=np.int64)
B = np.zeros((32,32),dtype=np.int64)
for m in range(32):
    n = m.bit_count()
    B[m,31^m] = sign(n*(n+1)//2)*wedge(m,31^m)
    G[10,m,m] = sign(n)
    for j in range(5):
        b = 1<<j
        if m&b:
            G[j,m^b,m]=2*sign((m&(b-1)).bit_count())
        else:
            G[5+j,m^b,m]=sign((m&(b-1)).bit_count())

@lru_cache(None)
def word(seq):
    """Antisymmetrized lower gamma matrices using Clifford subtraction."""
    if not seq: return I32
    if len(set(seq))!=len(seq): return np.zeros_like(I32)
    a,*tail=seq
    tail=tuple(tail)
    out=G[a]@word(tail)
    for j,b in enumerate(tail):
        if DUAL[a]==b: out=out-sign(j)*word(tail[:j]+tail[j+1:])
    return out

def names():
    labels = [f"b{i+1}" for i in range(5)]+[f"z{i+1}" for i in range(5)]+["t"]
    lab=lambda s: ",".join(labels[i] for i in s)
    return {
        "odd_inputs": [f"lor({lab(p)})" for p in PAIRS]+[f"psi[{labels[x]}]#{m}" for x in AX for m in range(32)],
        "even_targets":[f"frame[{labels[x]}]^{labels[y]}" for x in AX for y in AX]+[f"C[{lab(p)}]" for p in TRIPLES]+[f"susy#{m}" for m in range(32)],
        "ghost_targets":[f"diff^{v}" for v in labels]+[f"formghost[{lab(p)}]" for p in PAIRS]}

def flat():
    """Bghost: u -> diffeo/form ghost. Cmap: Lorentz/psi -> frame/C/w."""
    check_stop()
    ghost=np.vstack([B[0]@G[DUAL[x]] for x in AX]+[B[0]@word(p) for p in PAIRS])
    c=np.zeros((121+165+32,55+352),dtype=np.int64)
    for j,(a,b) in enumerate(PAIRS):
        c[DUAL[b]*11+a,j]=1
        c[DUAL[a]*11+b,j]=-1
        c[286:,j]=word((a,b))[:,0]  # target SUSY row scaled by 2
    for x in AX:
        block=slice(55+32*x,55+32*(x+1))
        for y in AX: c[11*x+y,block]=B[0]@G[DUAL[y]]
    for j,indices in enumerate(TRIPLES):
        for k,x in enumerate(indices):
            c[121+j,55+32*x:55+32*(x+1)]=-sign(k)*B[0]@word(indices[:k]+indices[k+1:])
    return ghost,c

def open_matrix():
    """55296 times E(Q,Q), the nonzero five-form part of (3.21)."""
    E=np.zeros((352,352),dtype=np.int64)
    five=tuple(range(5))
    def tang(indices):
        if len(set(indices))!=len(indices): return np.zeros_like(I32)
        if any(k not in five for k in indices): return np.zeros_like(I32)
        rest=tuple(k for k in five if k not in indices)
        seq=tuple(indices)+rest
        sig=sign(sum(x>y for i,x in enumerate(seq) for y in seq[i+1:]))
        return sig*factorial(len(rest))*word(rest)
    for mu in AX:
        for nu in AX:
            l,r=DUAL[mu],DUAL[nu]
            mat=(-144*tang((l,r))-12*tang((l,))@G[nu]
                 -12*G[mu]@tang((r,))+G[mu]@tang(())@G[nu])
            E[32*mu:32*(mu+1),32*nu:32*(nu+1)] = mat@B
    assert np.array_equal(E,E.T)
    return E

def pivots(matrix):
    rr,rank=Rat(matrix.tolist()).rref()
    cols=[next(j for j in range(rr.ncols()) if rr[i,j]) for i in range(rank)]
    return cols

def intbasis(block):
    return block[:,pivots(block)]

def write_result(name, result):
    check_stop()
    (HERE/name).write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")

def main():
    tic=process_time()
    gh,C=flat()
    E=open_matrix()
    assert all(np.array_equal(G[i]@G[j]+G[j]@G[i],2*int(DUAL[i]==j)*I32) for i in AX for j in AX)
    assert not np.any(gh@C[286:]) and not np.any(C[:,55:]@E)
    assert not np.any(B@B+I32)
    bits=pivots(gh)
    cols=pivots(C)
    rows=pivots(C.T)
    eidx=pivots(E)
    rank=2*len(bits)+2*len(cols)+len(eidx)
    assert rank==419,(len(bits),len(cols),len(eidx),rank)
    labels=names()
    # For the literal coordinate slice E is symmetric with invertible pivot principal minor.
    assert Rat(E[np.ix_(eidx,eidx)].tolist()).rank()==len(eidx)
    assert Rat(C[np.ix_(rows,cols)].tolist()).rank()==len(cols)
    data={"ambient_bv_dimension":1606,"algebraic_differential_rank":rank,
          "residual_dimension":1606-2*rank,"rank_ghost":len(bits),"rank_matter":len(cols),"rank_open":len(eidx),
          "matter_input_pivots":[labels["odd_inputs"][i] for i in cols],
          "matter_target_pivots":[labels["even_targets"][i] for i in rows],
          "ghost_input_masks":bits,"ghost_target_pivots":[labels["ghost_targets"][i] for i in pivots(gh.T)],
          "open_pivot_spinor_sources":[labels["odd_inputs"][55+i].replace("psi","Kpsi") for i in eidx],
          "syzygies":"B C_w=0, C_psi E=0, E symmetric","cpu_seconds":process_time()-tic}
    write_result("flat-pivot-atlas.json",data)
    print({k:v for k,v in data.items() if 'pivot' not in k and 'masks' not in k})

if __name__=="__main__":
    main()
