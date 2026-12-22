"""Rank and angular moment of transverse CK tangent shifts on OGr(2,11)."""
from fractions import Fraction as Q
from itertools import combinations, product
import json
from A0016_angular_face import determinant, two_variable_integral
from A0016_geometry import DIM, pairing, unit, sum_scaled
from A0016_residues import plucker
from A0017_loop_measure import seq


def rows(t):
    lam=sum_scaled(unit(0),unit(7),t)
    v=[seq((h,j+5),lam) for h,j in product((3,4),range(3))]
    a=[seq((h,j),lam) for h,j in product((3,4),range(3))]
    b=[seq((h,10),lam) for h in (3,4)]+[seq((3,4),lam)]
    pivots=[(7^(1<<j))|(1<<h) for h,j in product((3,4),range(3))]
    pivots += [(1<<h)|(1<<j) for h,j in product((3,4),range(3))]+[8,16,24]
    m=[[x[s] for s in pivots] for x in v+a+b]
    assert all(row[j]==0 for i,row in enumerate(m) for j in range(15) if i!=j)
    assert [abs(row[j]) for j,row in enumerate(m)]==[abs(t)]*6+[1]*9
    return [row[i] for i,row in enumerate(m)]


def skew_action(a,b,v):
    out=[0]*5
    out[a]=v[b]
    out[b]=-v[a]
    return out


def graph_chart(z):
    # Coordinates of the two-plane in W. Six horizontal tangent coordinates
    # are its two columns along the three dual spectators in W*. A lowering
    # two-form B acts by v -> i_v B in these coordinates.
    v,w=list(z[:3])+[1,0],list(z[3:])+[0,1]
    basis=list(product((3,4),range(3)))
    derivatives=[]
    for h,j in basis:
        out=[skew_action(j,h,c) for c in (v,w)]
        derivatives.append([out[k][l] for k,l in product(range(2),range(3))])
    assert derivatives==[[int(i==j) for j in range(6)] for i in range(6)]
    return int(determinant(derivatives))


def dual_probes():
    n=[(1<<h)|(1<<j) for h,j in product((3,4),range(3))]
    cols=[unit(31^q) for q in n]
    for i,v in enumerate(cols):
        if pairing(unit(n[i]),v)<0:cols[i]=[-x for x in v]
    for lam in (unit(0),sum_scaled(unit(0),unit(7),3),
                sum_scaled(unit(0),unit(28),-5)):
        got=[[pairing(seq((j,h),lam),p) for p in cols] for h,j in product((3,4),range(3))]
        assert got==[[int(i==j) for j in range(6)] for i in range(6)]
        for j,k in combinations(range(3),2):
            assert all(pairing(seq((j,k),lam),p)==0 for p in cols)
    return n


def threshold_counts():
    # Each C can lose up to two of its three Y's after the first theta pair.
    # The gravitino can lose at most one, and the ghost contributes no loss
    # to the bound. Include C at higher order and improvements of only one Y.
    # Track upgraded physical slots only: irrelevant extra pairs may be put
    # into other factors, up to the theta budget.
    cases=[]
    for u in (3,4):
        costs=[]
        for one in range(u+1):              # theta5 C with two Y lost
            for higher in range(u+1):        # theta>=7 C with two Y lost
                for smaller in range(u+1):   # distinct single-Y losses
                    if one+2*higher+smaller<=u and 2*(one+higher)+smaller>=6:
                        costs.append(one)
        minimum=min(costs)
        assert minimum==6-u
        cases.append(dict(extra_pairs=u,required_loss_of_Y=6,
                          minimum_theta5_C_terms_in_one_Y_quotient=minimum))
    return cases


if __name__=='__main__':
    dy={t:rows(t) for t in (0,1,-2,3,7)}
    frames=[(0,)*6,(2,-1,3,5,7,4),(1,2,1,-5,4,3)]
    assert two_variable_integral(31)==Q(1,plucker(31))==Q(1,9791320)
    print(json.dumps(dict(full_projective_shift_pivot_diagonals=dy,
        horizontal_nonzero_type_count=9,vertical_suppressed_type_count=6,
        constant_grade_three_probes_dual_to=dual_probes(),
        independent_horizontal_jacobians=[graph_chart(z) for z in frames],
        all_horizontal_conversion_normal_order=0,angular_unit_moment="1/9791320",
        raw_source_threshold=threshold_counts()),indent=2))
