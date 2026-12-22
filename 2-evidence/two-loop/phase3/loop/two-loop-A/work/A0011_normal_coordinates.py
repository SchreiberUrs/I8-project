"""Match the split seven-vector of B7 to the two actual five-/six-plane velocity charts.
Use the local unitary chirality transform and the missing graviton at raised k1."""
from A0011_velocity_source import bw,W
from B7_small_velocity import normal_projection
from B6_splitframe import geometry,lift
from A0010_verify_matrix import controls
from replay_A0010 import digest
from fractions import Fraction as Q
from flint import fmpq_mat
from collections import Counter
from functools import cache
from pathlib import Path
import six_chirality_transform as CH,json
@cache
def convert(m):
    # B's external occupation words are unit Fock testers. The archived
    # residual body first removes its five-plane Fourier normalization in CH.convert.
    # On a unit external tester only the orthogonal Hadamard remains after Hodge.
    occ=[((m>>(2*i))&3).bit_count() for i in range(4)]
    degree=4+occ[0]+occ[2]-occ[1]-occ[3]
    assert degree%2==0
    return {k:Q(v,2**(degree//2)) for k,v in CH.rotation(2,m).items()}
def raw(mask):
    words=[(mask>>(2*f))&3 for f in range(4)]
    sign=(-1)**sum((3+f)*w.bit_count() for f,w in enumerate(words))
    return sum((1,0,3,2)[w]<<(2*f) for f,w in enumerate(words)),sign
def convert_unit(u):
    d=Counter()
    for m,c in u.items():
        n,sg=raw(m)
        for k,v in convert(n).items():d[k]+=sg*c*v
    return {k:v for k,v in d.items() if v}
def main():
    controls();mm,A,R,C=normal_projection()
    y=[convert_unit({m:Q(str(A[i,j])) for i,m in enumerate(mm) if A[i,j]}) for j in range(7)]
    vac=convert_unit({0:1});assert len(vac)==1;v,cf=next(iter(vac.items()));assert v==85
    # The coefficient of one second-little selector versus three first selectors
    # is the covector on C6 with four lower-spinor factors, including its sign.
    new=[v^(3<<(2*k)) for k in range(4)]
    targets=[{w:cf for w in new},{w:cf*(1 if i<2 else -1) for i,w in enumerate(new)}]
    cols=sorted(set(vac).union(*[set(d) for d in y+targets]));B=fmpq_mat([[str(d.get(k,0)) for d in y] for k in cols])
    ans=[]
    for t in targets:
        b=fmpq_mat([[str(t.get(k,0))] for k in cols])
        a=(B.transpose()*B).solve(B.transpose()*b);assert B*a==b,(a.tolist(),(B*a-b).tolist())
        ans.append([str(r[0]) for r in a.tolist()])
    assert ans==[['0']*6+['1'],['1','0','0','-1','0','0','0']]
    # The normalized 6D exterior rotation is an isometry on all 128 even unit words.
    even=[m for m in range(256) if m.bit_count()%2==0]
    U=fmpq_mat([[str(convert(m).get(k,0)) for m in even] for k in even])
    from flint import fmpq_mat as Mat
    assert U.transpose()*U==Mat([[int(i==j) for i in even] for j in even])
    # For an equal-degree archived body, the old convention removed by
    # CH.convert is exactly 4^(b-d/2). Check all 18+ exterior input monomials.
    for m in even:
        sizes=[((m>>(2*i))&3).bit_count() for i in range(4)]
        if len(set(sizes))!=1:continue
        weight=Q(4)**(sizes[0]-1)
        assert CH.convert({m:Q(1)},2)=={k:weight*w for k,w in convert(m).items()}
    return dict(vacuum_raw_amplitude=str(cf),orthogonal_even_words=len(even),local_matrix_rank=B.rank(),parallel_all_lowerings=ans[0],
      perpendicular_opposite_lowerings=ans[1],convention='two chiral then two antichiral species',
      sha256={p.name:digest(p) for p in (Path(__file__),bw/'B7_small_velocity.py',Path(CH.__file__),bw/'B7-small-velocity.json')})
if __name__=='__main__':print(json.dumps(main(),indent=1))

