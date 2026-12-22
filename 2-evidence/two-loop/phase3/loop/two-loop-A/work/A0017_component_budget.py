"""Exact source and zero-mode necessary conditions for the normalized CJS upper.

Tracks unconverted and CK tangent-shifted strict symbols. Positive rows are
only necessary conditions. All ranks and degree counts are exact.
"""
from itertools import combinations
import json
from A0016_geometry import BLADES,DIM,blade,gamma,pairing,rref,sum_scaled,unit
from A0017_loop_measure import seq


def conormal_tests():
    output=[]
    for t in (0,1,-2,3):
        z=sum_scaled(unit(0),unit(7),t)
        tangent=[z]+[blade(i,j,z) for i,j in BLADES]
        forms=[gamma(a,z) for a in range(11)]
        assert not any(pairing(v,w) for v in tangent for w in forms)
        dimension=len(rref(forms,DIM)[1])
        assert dimension==(9 if t else 6)
        output.append(dict(t=t,rank_of_lambda_gamma_theta=dimension,
                           tangent_Y_annihilations=len(tangent)*len(forms)))
        if t:
            conormal=[gamma(a,z) for a in (0,1,2,3,4,5,6,7,10)]
            for i,j in ((3,4),(4,3)):
                # b1(DD) uses gamma_i lambda times a triple-creator angular
                # R1 row. In the normalized 9-dimensional quotient the single
                # creator lies entirely in the suppressed six-row block.
                row=[pairing(x,gamma(i,z)) for x in conormal]
                assert sum(v!=0 for v in row)==1 and row[j]!=0 and abs(row[j])==2*abs(t)
                assert all(not pairing(gamma(i,z),unit(d)) for d in range(DIM) if d.bit_count()==2)
    return output


def budgets():
    # (intrinsic raw r before conversions, ordinary D, number of Lorentz N).
    table={'b0':(0,1,0),'b1_DD':(1,2,0),'b1_Np':(1,0,1),
           'b2_DN':(2,1,1),'b3_NN':(3,0,2),
           'R0':(0,0,0),'R1':(1,1,0),'R2':(2,0,1),'T':(3,0,1)}
    for name,(r,d,n) in table.items():
        assert d+2*n<=r+int(name.startswith('b'))
    # n=11, nine three-forms, one gravitino, one supersymmetry ghost.
    # theta >= 34+2u; each higher theta pair can cost at most two Y factors.
    # The 9 three-forms and the gravitino have at least 29-2u Y factors.
    rows=[]
    for k in range(6,24):
        for m in range(k,46):
            for u in range(28):
                required_theta=34+2*u-(10+k)
                independent_D=14+m-18
                external_D=14+2*m-k-18
                required_Y=max(0,29-2*u-9)
                if required_theta<=external_D and required_Y<=independent_D:
                    rows.append((k,m,u))
    assert min(m for k,m,u in rows)==18
    assert max(k for k in range(16))<min(m for k,m,u in rows)
    assert min(m for k,m,u in rows if u==0)==24
    assert min(m-k for k,m,u in rows if k==6)==12
    ext={k:dict(max_external_D=14+k-18,
                minimum_remaining_theta=34-(14+k-18),target_theta=10+k)
         for k in range(6,16)}
    assert all(34-(14+k-18)>10+k for k in range(6,14))
    return dict(unconverted_kernel_types=table,upper_external_theta_min=34,
                top_theta_required_at_intrinsic_k='10+k',
                minimum_source_Y_at_2u_higher_theta='max(0,29-2u)',
                unconverted_degree_ledger=ext,
                minimum_raw_r_necessary_for_any_upper=18,
                minimum_raw_r_if_all_leading_theta=24,
                minimum_conversions_when_intrinsic_k_is_six=12,
                pairs_u_at_raw_threshold_and_six_intrinsic=sorted(u for k,m,u in rows if k==6 and m==18),
                first_threshold_is_only_necessary=True)


if __name__=='__main__':
    print(json.dumps(dict(ranks=conormal_tests(),upper_source=budgets()),indent=2))
