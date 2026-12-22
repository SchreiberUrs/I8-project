"""Fixed eight-plane support and a single negative boost weight for the calibrated ghost-zero row."""
from fractions import Fraction as Q
from math import comb, prod
from itertools import combinations
from zipfile import ZipFile
from pathlib import Path
import json,hashlib
from B8_nine_plane_d9 import W,PACK,inner
from flint import fmpq_mat

def mat(x):
    return fmpq_mat([[str(v) for v in row] for row in x])
def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def upper():
    with ZipFile(PACK) as z:
        h=json.loads(z.read('d9-ordinary-cut-coverage.json'))['geometries'][0]['center']
    shear=tuple(map(Q,('-5/22','3/11','-5/22','3/11','0')))
    p=[tuple(x)+(0,)*5 for x in h[:8]]+[tuple(h[8])+shear,tuple(h[9])+tuple(-x for x in shear)]
    R=(1,2,3,5,1)
    normal9=tuple(-x for x in R)+(0,0,0,0,1)
    s=tuple(-h[8][4]*t for t in R[:4])+(1,)+(0,0,0,0,1)
    # These are the two independent normals inside the ten-dimensional Witt space.
    assert inner(normal9,normal9)==-2 and inner(s,s)==2 and inner(normal9,s)==0
    assert all(inner(t,normal9)==inner(t,s)==inner(t,t)==0 for t in p)
    assert all(sum(c)==0 for c in zip(*p))
    rank=mat(p).rank()
    G=[[inner(x,y) for y in p] for x in p]
    gram_rank=mat(G).rank()
    all_units=0
    for size in range(1,8):
        for subset in combinations(range(8),size):
            for ch in (8,9):
                q=tuple(sum(a) for a in zip(p[ch],*(p[i] for i in subset)))
                assert inner(q,q) and inner(q,s)==inner(q,normal9)==0
                all_units+=1
    assert (rank,gram_rank,all_units)==(5,2,508)
    return dict(s=s,H9_witt_normal=normal9,rank=rank,gram_rank=gram_rank,proper_charged_subsets=all_units)
def angular():
    # On the binary cover of Spin(3), the zonal line is x^ell y^ell for its axial torus.
    # The two null lines of a perpendicular boost are x+y and x-y.
    # The coefficient of boost weight -2 is the coefficient of U^(ell-2) V^(ell+2).
    vals=[]
    for ell in range(0,23,2):
        b=sum((-1)**j*comb(ell,j)*comb(ell,ell+2-j) for j in range(ell+1)
               if 0<=ell+2-j<=ell)
        exp=0 if not ell else (-1)**((ell+2)//2)*comb(ell,(ell+2)//2)
        assert b==exp and bool(b)==bool(ell)
        vals.append((ell,b))
    return vals
def rank_eight_divisor():
    # A maximal rank-eight column span whose Gram form has corank one:
    # seven Euclidean axes, one null e. In its four-dimensional complementary block e,f,a,b,
    # two nondegenerate normal directions a+ue and b+ve give regular H9 choices through the divisor.
    # Frame columns of [a+ue,b+ve] at u=2,v=-3, with a^2=b^2=1.
    metric=mat([[0,1,0,0],[1,0,0,0],[0,0,1,0],[0,0,0,1]])
    N=mat([[2,-3],[0,0],[1,0],[0,1]])
    assert N.transpose()*metric*N==mat([[1,0],[0,1]])
    e=mat([[1],[0],[0],[0]])
    assert N.transpose()*metric*e==mat([[0],[0]])
    # The corank-one Gram derivative on the moving eighth vector e+t f is 2.
    return dict(corank_one_normal_gram=['1','0','0','1'],gram_uniformizer_coefficient=2,
                smaller_rank_codim={k:11+k-2*8+1 for k in (8,9,10)})
def main():
    A=W.parents[1]/'two-loop-A';files=[Path(__file__),PACK,W/'B9-young-gram.json',A/'outbox/REPORT-A-0012.md',
        A/'work/A0012-onepoint-upper.json',A/'work/A0012-final-manifest.json']
    out=W/'B9-zero-recoil.json'
    out.write_text(json.dumps(dict(upper=upper(),lower_rank={'arbitrary_primary':list(range(1,9)),
        'rigid_nine_conserved':8},negative_two_overall_power_of_two_stripped=angular(),
        divisor=rank_eight_divisor(),inputs={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files}),
        separators=(',',':'))+'\n',encoding='utf-8')
    print(upper(),angular(),hashlib.sha256(out.read_bytes()).hexdigest())
if __name__=='__main__':
    main()
