"""Three contact partitions on the actual adjacent four-cut, at a rational lift of C's frame."""
import ast
import json
import sys
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
INPUT = HERE / "E0003_inputs"
sys.dont_write_bytecode = True
sys.path.insert(0,str(INPUT))
from A0016_geometry import PAIR_SIGNS, gamma as witt, pairing, rref, unit, kernel


def load_momenta():
    # Execute only the copied fixture's pure kinematic definitions.
    tree = ast.parse((INPUT / "physical_gravitino_cut.py").read_bytes())
    names = {"SIG","AXES","POLS","PLANE","vector","add","dot","momenta"}
    def selected(n):
        if isinstance(n,ast.FunctionDef):
            return n.name in names
        return isinstance(n,ast.Assign) and isinstance(n.targets[0],ast.Name) and n.targets[0].id in names
    tree.body = [n for n in tree.body if selected(n)]
    scope = {"combinations": combinations}
    exec(compile(tree,str(INPUT / "physical_gravitino_cut.py"),"exec"),scope)
    return scope


FX = load_momenta()
SIG,AX = FX["SIG"],range(11)
PAIRS = list(combinations(AX,2))
BASIS = [unit(i) for i in range(32)]


def add(x,y):
    return [a+b for a,b in zip(x,y)]


def scale(x,k):
    return [k*a for a in x]


def scalar(x,y):
    return sum(a*b for a,b in zip(x,y))


def lower(x):
    return [a*b for a,b in zip(SIG,x)]


def dot(x,y):
    return scalar(x,lower(y))


def mv(m,v):
    return [scalar(row,v) for row in m]


def orthogonal(seed=4711):
    raw = np.random.default_rng(seed).integers(0,1048573,(11,11)).tolist()
    X = [[SIG[i]*(raw[i][j]-raw[j][i]) for j in AX] for i in AX]
    aug = [[F(int(i==j)-X[i][j]) for j in AX]+[F(int(i==j)+X[i][j]) for j in AX] for i in AX]
    reduced, pivots = rref(aug,11)
    assert list(pivots)==list(AX)
    O = [row[11:] for row in reduced]
    columns = list(zip(*O))
    assert all(dot(columns[i],columns[j])==(SIG[i] if i==j else 0) for i in AX for j in AX)
    # det(I-X) = det(I+X) by X^T = -g X g; Cayley therefore has det +1.
    return O


def fixture():
    p,k = FX["momenta"](FX["vector"]({2:3,7:5}))
    v = FX["vector"](dict(zip(FX["PLANE"],[-3,3,1,3])))
    assert dot(k[0],v)==-12 and dot(v,v)==8
    shifted = [add(a,scale(v,3)) for a in k]
    assert [dot(q,q) for q in shifted]==[0,288,0,0,0]
    O = orthogonal()
    # C0011 transforms covectors (C0008 p_low/k_low).
    p = [mv(O,lower(a)) for a in p]
    shifted = [mv(O,lower(a)) for a in shifted]
    assert all(add(shifted[i],p[i])==shifted[(i+1)%5] for i in range(5))
    return O,p,shifted


def ga(i,v):
    if i==10:
        return witt(10,v)
    c,h=witt(i%5,v),witt(5+i%5,v)
    return add(c,h) if i<5 else add(h,scale(c,-1))


def blade(indices,v):
    if len(set(indices))!=len(indices):
        return [0]*32
    for i in reversed(indices):
        v=ga(i,v)
    return v


def M(z):
    # C0004_bghost.bil uses minus for the two-matrix spinor product.
    return [[-pairing(z,blade((a,b),z)) for b in AX] for a in AX]


def coordinates(t=2,tilted=False):
    lam=add(unit(0),scale(unit(7),t))
    if tilted:
        # Compact Spin rotations on equal-sign axes preserve the contour and
        # sample further flag charts. Each factor has unit Hermitian norm.
        for a,b in [(0,3),(1,4),(2,10),(5,8),(6,9)]:
            lam=add(scale(lam,F(3,5)),scale(blade((a,b),lam),F(4,5)))
    bar=[PAIR_SIGNS[31-i]*lam[31-i] for i in range(32)]
    assert pairing(lam,bar)==1+t*t
    assert all(pairing(z,ga(a,z))==0 for a in AX for z in (lam,bar))
    m,n=M(lam),M(bar)
    lo=[[SIG[a]*SIG[b]*m[a][b] for b in AX] for a in AX]
    eta=sum(lo[a][b]*n[a][b] for a in AX for b in AX)
    assert eta==32*t*t
    # Construct the actual two-R0 contraction independently in the two ways.
    kernel0=[[F(sum(lo[a][b]*n[a][i]*n[b][j] for a in AX for b in AX),eta**2)
              for j in AX] for i in AX]
    assert all(kernel0[i][j]==F(n[i][j],2*eta) for i in AX for j in AX)
    return lam,bar,n,eta,kernel0


def contacts(p,k,kernel0):
    x,y,z=p[0],p[1],k[0]
    pi=lambda a,b:scalar(a,mv(kernel0,b))
    # Order [(x,y),z], [(y,z),x], [(z,x),y], all three Koszul coefficients
    # referred to one common theta product after reordering the marked leg.
    return [pi(a,b)*pi(add(a,b),c) for a,b,c in [(x,y,z),(y,z,x),(z,x,y)]]


def main():
    O,p,k=fixture()
    cases=[]
    for t,tilt in [(1,False),(2,False),(2,True)]:
        lam,bar,n,eta,pi=coordinates(t,tilt)
        parts=contacts(p,k,pi)
        assert all(parts) and sum(parts)==0
        normalized=[x/parts[-1] for x in parts]
        # Unshifted, counterfactual edge weights: 1,1,1/2. Unit germ: 1,1,1.
        assert sum(a*b for a,b in zip(normalized,[1,1,F(1,2)]))==-F(1,2)
        cases.append(dict(t=t,tilted=tilt,eta=str(eta),support_bar=sum(bool(v) for v in bar),
                          exchange_momentum_factors=list(map(str,parts)),normalized=list(map(str,normalized)),
                          equal_weight_sum="0",unequal_weight_sum_over_chosen="-1/2"))
    channels=[dot(add(a,b),add(a,b)) for a,b in [(p[0],p[1]),(p[1],k[0]),(k[0],p[0])]]
    assert channels==[-32,-256,288]
    print(json.dumps(dict(cayley_seed=4711,arithmetic="Q",marks="Lambda_0, U_1; contracted k1",
         four_cut=["k0","k2","k3","k4"],routed_squares=[str(dot(v,v)) for v in k],
         channel_squares=list(map(str,channels)),cases=cases),indent=2))


if __name__=="__main__":
    main()
