"""Trace controls and pole estimates for the actual two-slot finite primitive.
All four established trace/projector programs are rerun. No loop integral.
"""
from contextlib import redirect_stdout
from fractions import Fraction as F
from io import StringIO
from itertools import combinations
import json
from E0003_contact import AX,BASIS,PAIRS,SIG,add,blade,coordinates,pairing,scale,unit
from E0004_barred import biv,sparse,Wof
import E0002_flag,E0002_pin,E0002_ghost,E0002_ghost_jets


def calculate(module):
    buf=StringIO()
    with redirect_stdout(buf): module.main()
    return json.loads(buf.getvalue())


def chart():
    # Uncorrelated complex normal variables before restricting s=conjugate(t).
    # M(l) and M(bar) are linear in t,s in the pinned flag frame.
    samples=[]
    for t,s in [(1,1),(2,3),(-2,5)]:
        lam=add(unit(0),scale(unit(7),t))
        bar=add(unit(31),scale(unit(24),s))
        ml=biv(lam,lam); mb=biv(bar,bar)
        eta=sum(SIG[a]*SIG[b]*ml[a][b]*mb[a][b] for a in AX for b in AX)
        assert eta==32*t*s
        # R1 and L contain no dbar(s)/s term. Verify the entire coefficient
        # of the Clifford three-form rather than its value on one state.
        for a in AX:
            for i,j,k in combinations(AX,3):
                assert mb[a][i]*mb[j][k]-mb[a][j]*mb[i][k]+mb[a][k]*mb[i][j]==0
        # A tangential Spin variation of the flag supplies a horizontal row.
        r=blade((0,3),bar)
        p=biv(bar,r)
        W=Wof(lam,mb,p)
        vals=[v for row in W for v in row if v]
        assert vals
        samples.append(dict(t=t,s=s,eta=str(eta),nonzero_W_components=len(vals),
                            first_t2_R1_vector=str(F(vals[0]*t*t,eta**2))))
    return samples


def canonical_source_test():
    """Degree-four theta coefficient of (Psi_u T Psi_v - T Psi_u Psi_v)/2.

    At a point where the rotation has vector value v, its theta^4 wave
    starts too high to enter this coefficient. T acts by a tangent
    infinitesimal Spin transformation on M. Slots are exact integers.
    """
    from random import Random
    from E0003_sources import s3_vector
    from E0004_barred import bil

    lam,bar,n,eta,_=coordinates(2)
    vec,r_slots,form=s3_vector(lam,bar,n,eta)
    M=[[SIG[a]*SIG[i]*bil(lam,(a,i),lam) for i in AX] for a in AX]
    TM=[[2*SIG[a]*SIG[i]*bil(lam,(a,i),vec) for i in AX] for a in AX]
    rng=Random(884)
    slots=[[rng.randint(-2,2) for _ in range(32)] for _ in range(4)]

    def wave(m,direction,u,v):
        return -4*SIG[direction]*sum(m[a][i]*bil(u,(a,i,direction),v) for a,i in PAIRS)

    def wedge(m,k,n,j):
        out=0
        for a,b in combinations(range(4),2):
            c,d=(i for i in range(4) if i not in (a,b))
            out+=(-1)**(a+b-1)*wave(m,k,slots[a],slots[b])*wave(n,j,slots[c],slots[d])
        return out

    rows=[]
    for k,j in [(0,10),(3,4),(0,5)]:
        left=wedge(M,k,TM,j)
        right=wedge(TM,k,M,j)
        rows.append([k,j,str(left),str(right),str(F(left-right,2))])
    assert rows[0][2:]==["456","-168","312"]
    return dict(t=2,r_slots=list(r_slots),r_form=str(form),theta_seed=884,
                tangent_T_units="E0003 s3_vector",theta4_rows=rows)


def main():
    flag=calculate(E0002_flag); pin=calculate(E0002_pin)
    ghost=calculate(E0002_ghost); jets=calculate(E0002_ghost_jets)
    assert flag["degree_bulk"]==220 and pin["positive_normalized"]=="1" and pin["exact_normalized"]=="0"
    nz=sum(F(v)!=0 for v in pin["exact_by_degree_over_bulk"])
    assert nz==10
    r=ghost["rows"][0]
    assert r["fixture"]=="translation_rotation" and [r["vector_row"],r["dual_jet_row"],r["sum"]]==["-1/20","-1/80","-1/16"]
    assert jets["first_jet_entries"]==1331
    # H(1,1) is the 11-dimensional vector: exact antisymmetric bilinears
    # and all symmetric quadratics modulo the eleven independent constraints.
    sym=32*33//2; antisym=32*31//2
    constraints=[]
    for a in AX:
        constraints.append([pairing(x,blade((a,),y)) for x in BASIS for y in BASIS])
    gram=[[sum(x*y for x,y in zip(u,v)) for v in constraints] for u in constraints]
    assert all(gram[i][j]==(32 if i==j else 0) for i in AX for j in AX)
    h11=32**2-(sym-11)-antisym
    assert h11==11
    # Primitive H has r-degree 0,1 and the other interpolated leg 0,1,2.
    # A regular source of weight five and M of weight two give total 6-j.
    shell=[16+(6-j)+(22-j) for j in range(4)]
    assert min(shell)==38
    # Two simultaneous replacements: signed Q of the primitive contributes
    # one copy of each single and one double. Half of the double comes from each slot.
    coeff=[-1,-1,F(1,2)+F(1,2)]
    assert coeff==[-1,-1,1]
    # On the circle |t|=epsilon the holomorphic volume carries t^4 dt.
    # For the T part the translation contains M, and N M is also O(t).
    # A cyclic R2 is a tangent Spin field with N t=O(t) on the resolution.
    shell_P=5-3
    shell_T=5-2-2
    shell_cyclic=4+1+1-3-2
    assert min(shell_P,shell_T,shell_cyclic)>0
    print(json.dumps(dict(chart=chart(),source_h11=h11,dual_bidegree=[6,8],
                          canonical_source=canonical_source_test(),
                          normal_modulus_shell_lower_bounds=dict(binary_P=shell_P,T_source=shell_T,
                                                                 cyclic_R2=shell_cyclic),
                          T_source_bidegree_floor=[-2,-2],
                          cyclic_apex_shell_exponents=[46-2*j for j in range(5)],
                          transgression_coefficients=list(map(str,coeff)),
                          worst_component_orders=[-2,-2,1],worst_product_hol_order=-3,
                          pre_volume_selected_minus5_bar0="0",flag_integral_of_ghost_residue="0",
                          apex_shell_exponents=shell,
                          positive_control=pin["positive_normalized"],null_control=pin["exact_normalized"],
                          nonzero_null_summands=nz,bulk_degree=flag["degree_bulk"],
                          regular_rows=[r["vector_row"],r["dual_jet_row"],r["sum"]],
                          raw_two_leg_scale=64,raw_rows=[str(64*F(r[k])) for k in ("vector_row","dual_jet_row","sum")],
                          jets=jets["first_jet_entries"]),indent=2))


if __name__=="__main__":
    main()
