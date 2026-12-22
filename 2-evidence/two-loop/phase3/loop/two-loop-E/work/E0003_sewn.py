"""Physical four-line gravitino sew in an explicitly transported local BV frame."""
from fractions import Fraction as F
from itertools import combinations
from math import prod
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
INPUT=HERE/"E0003_inputs"
sys.dont_write_bytecode=True
sys.path.insert(0,str(INPUT))
try:
    import flint
except ImportError:
    sys.path.append(str(HERE.parents[2]/"work/order2-explicit/runtime-local"))
    import flint
import physical_gravitino_cut as fx


def spin_trace(block):
    # Partial trace over the eleven vector indices leaves a single spin matrix.
    return [[sum(int(block[32*a+i,32*a+j]) for a in range(11)) for j in range(32)] for i in range(32)]


def trace_product(spin,m):
    return sum(int(m[i,j])*spin[j][i] for i,j in zip(*np.nonzero(m)))


def sew(reference):
    p,k=fx.momenta(fx.vector({2:3,7:5}))
    v=fx.vector(dict(zip(fx.PLANE,(-3,3,1,3))))
    k=[fx.add(x,tuple(3*a for a in v)) for x in k]
    assert [fx.dot(x,x) for x in k]==[0,288,0,0,0]
    n,d={},{}
    for i in (0,2,3,4):
        n[i],d[i]=fx.cut_projector(k[i],reference)
        assert n[i].rank()==128
    den=prod(d.values())
    vertex={i:fx.pauli(p[i],fx.POLS[i]) for i in range(1,5)}
    rest=(n[2]*vertex[2])*(n[3]*vertex[3])*(n[4]*vertex[4])*n[0]
    left,right=spin_trace(vertex[1]*rest),spin_trace(rest*vertex[1])
    # M=slash(p0 wedge s) in divided blade convention, with plane momentum lowered.
    # rank-three Majorana adjoint equals M. tr(M^sharp V1 rest), tr(V1 M rest).
    results={}
    for a,b in combinations(fx.COMPLEMENT,2):
        m=sum((fx.SIG[j]*pj*fx.antisym((j,a,b)) for j,pj in enumerate(p[0]) if pj),fx.ZERO.copy())
        one=F(trace_product(left,m),den)
        two=F(trace_product(right,m),den)
        if one or two:
            from A0016_geometry import PAIR_SIGNS
            charge=np.zeros((32,32),dtype=np.int64)
            for j,sign in enumerate(PAIR_SIGNS):
                charge[j,31-j]=sign
            assert np.array_equal(-charge@m.T@charge,m)
            ident=flint.fmpz_mat(np.eye(352,dtype=np.int64).tolist())
            mm=flint.fmpz_mat(np.kron(np.eye(11,dtype=np.int64),m).tolist())
            vp=(ident+mm)*vertex[1]*(ident+mm)
            vm=(ident-mm)*vertex[1]*(ident-mm)
            # The odd part of a quadratic polynomial gives the exact first
            # variation of the dressed Pauli vertex, independently of the
            # preceding two partial traces which represent collapsed exchanges.
            contact2=(vp-vm)*rest
            quartic=F(sum(int(contact2[j,j]) for j in range(352)),2*den)
            total=quartic-one-two
            assert total==0 and quartic!=0
            results[f"{a},{b}"]=dict(exchange=[str(-one),str(-two)],
                                     quartic=str(quartic),sum=str(total))
    return results


def main():
    import json
    plus=sew(fx.vector({2:1,7:1}))
    minus=sew(fx.vector({2:1,7:-1}))
    assert set(plus)==set(minus)=={"8,9"}
    print(json.dumps(dict(gauge_frames=["q=e2+e7","q=e2-e7"],live_edges=[0,2,3,4],
                          component_endpoints=128,raw_individuals=[plus,minus],
                          totals_after_contact=[plus["8,9"]["sum"],minus["8,9"]["sum"]],
                          interpretation="local BV change of gravitino frame, canonical source included; no normalization of CK by this auxiliary frame"),indent=2))


if __name__=="__main__":
    main()
