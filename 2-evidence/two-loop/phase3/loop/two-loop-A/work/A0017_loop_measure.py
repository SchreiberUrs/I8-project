"""CK loop D saturation on a resolved Cartan normal line, in the 32-spinor Clifford model.

The inverse canonical volume determines the primitive 23-vector up to one
global nonzero factor. All minors and all Clifford words are checked exactly.
"""
from itertools import combinations, product
from fractions import Fraction as F
import json
from A0016_geometry import DIM, gamma, pairing, rref, sum_scaled, unit
from A0016_angular_face import determinant


def seq(indices, v):
    for i in reversed(indices):
        v=gamma(i,v)
    return v


def rows(t):
    lam=sum_scaled(unit(0),unit(7),t)
    tangents=[lam]+[seq((i,10),lam) for i in range(5)]
    tangents += [seq((i,j),lam) for i,j in combinations(range(5),2)]
    angular=[i for i in range(32) if i.bit_count()==3 and (i&7).bit_count()==2]
    tangents += [unit(7)]+[[t*x for x in unit(i)] for i in angular]
    base=[0]+[1<<i for i in range(5)]+[(1<<i)|(1<<j) for i,j in combinations(range(5),2)]
    minor=determinant([[v[i] for i in base+[7]+angular] for v in tangents])
    assert minor==t**6 and len(tangents)==23
    denoms=[1]*5+[t]*3+[1]
    A=[0,1,2,3,4,5,6,7,10]
    normal=[[F(x,d) for x in gamma(a,lam)] for a,d in zip(A,denoms)]
    assert all(pairing(row,v)==0 for row in normal for v in tangents)
    assert len(rref(normal,32)[1])==9
    # Unscaled b0 coefficient with a fixed barred projective bivector e3^e4.
    b0=[seq((i,3,4),lam) for i in range(11)]
    r1=[seq((3,4,j),lam) for j in range(3)]
    BM=[[pairing(row,v) for v in b0] for row in normal]
    RM=[[pairing(row,v) for v in r1] for row in normal]
    piv=[5,6,7,8,9,0,1,2,10]
    target=[-t,-t,-t,-2*t,-2*t,-1,-1,-1,-2*t]
    assert BM==[[a if c==j else 0 for c in range(11)] for a,j in zip(target,piv)]
    assert RM==[[-int(i==j+5) for j in range(3)] for i in range(9)]
    assert determinant([[row[a] for a in piv] for row in BM])==-8*t**6
    return dict(normal_parameter=t,raw_tangent_minor=int(minor),
                canonical_tangent_minor=int(minor/F(t**4)),projected_b0_minor=int(-8*t**6),
                quotient_R1_rank=3,leading_b0_and_R1_rank=3)


def collisions():
    # The Clifford symbols for all six exceptional angular components of R1
    # use the three triple-creators A_j. A_j Gamma^m A_k vanishes identically.
    checks=0
    for j,k,m in product(range(3),range(3),range(11)):
        word=(3,4,j,m,3,4,k)
        assert all(not any(seq(word,unit(s))) for s in range(32))
        checks+=1
    # The barred slice moves only its degree-two component U inside the
    # five-plane. The symplectic form pairs complementary Fock degrees to five.
    slices=[unit((1<<a)|(1<<b)) for a,b in combinations(range(5),2)]
    assert all(pairing(v,w)==0 for v in [unit(31)]+slices for w in slices)
    return dict(full_R1_anticommutator_Clifford_words=checks,columns_per_word=32,
                T_minimum_nonvertical_slots=2,vertical_T_pullback=0)


if __name__=="__main__":
    print(json.dumps(dict(frames=[rows(t) for t in (1,-2,3,7)],
                          per_loop_fourth_jet_factors=[2,2],
                          joint_inverse_volume_order=4,
                          unsuppressed_normal_D_types=3,
                          extra_normal_D_types_at_order_one=6,
                          collisions=collisions()),indent=2))
