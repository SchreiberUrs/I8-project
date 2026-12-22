"""Top barred degree and single-symbol angular restrictions for CK (2.30).

Checks the linear tensor statement with every five-form left free. No
two-b operator, K-word or smoothing is evaluated. Exact rational frame.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from E0003_contact import AX,BASIS,PAIRS,SIG,add,blade,rref,scale
from E0004_barred import biv,parity,setup,sparse
import json


def projective_rows(m,forms):
    a,b=next((a,b) for a,b in PAIRS if m[a][b])
    return [[p[i][j]-F(m[i][j],m[a][b])*p[a][b] for i,j in PAIRS] for p in forms]


def antisymmetric_index(indices):
    if len(set(indices))!=len(indices):
        return None,0
    return tuple(sorted(indices)),parity(indices)


def lower(m):
    return [[SIG[i]*SIG[j]*v for j,v in enumerate(row)] for i,row in enumerate(m)]


def three_form(m,p):
    """21 times the antisymmetrized coefficient of DD or N[ij p k].

    Suppress the common scaling of L and eta. Keys are (ijk,ABCDE).
    ABCDE labels one of the 462 independent lambda-five-form components.
    """
    out=defaultdict(int)
    for data,variation,sg in [(m,p,1),(p,m,-1)]:
        for a,b,x in sparse(data):
            for c,d,y in sparse(variation):
                for i,j in PAIRS:
                    tri,orient=antisymmetric_index((i,j,d))
                    five,chir=antisymmetric_index((a,b,c,i,j))
                    if orient and chir:
                        out[tri,five]+=7*sg*x*y*SIG[d]*orient*chir
                if d==b and a!=c:
                    for tri in combinations(AX,3):
                        five,chir=antisymmetric_index((a,c)+tri)
                        if chir:
                            out[tri,five]+=6*sg*x*y*SIG[b]*chir
    return {k:v for k,v in out.items() if v}


def contract(w,A):
    out=defaultdict(int)
    for (idx,five),value in A.items():
        for j,i in enumerate(idx):
            out[idx[:j]+idx[j+1:],five]+=(-1)**j*w[i]*value
    return {k:v for k,v in out.items() if v}


def run():
    _,bar,eta,_,m,_,tangent=setup(2,False)
    p=[biv(bar,r) for r in tangent]
    proj=projective_rows(m,p)
    _,independent=rref(list(zip(*proj)),len(tangent))
    assert len(independent)==15 and len(tangent)-len(independent)==8
    _,axes=rref(m,len(AX))
    assert len(axes)==2
    # Since m is antisymmetric, the pivot columns also select independent rows.
    plane=[[SIG[i]*m[j][i] for i in AX] for j in axes]
    assert all(sum(SIG[i]*u[i]*v[i] for i in AX)==0 for u in plane for v in plane)
    mdown=lower(m)
    for u in plane:
        for spin in BASIS:
            slashed=[sum(u[i]*blade((i,),spin)[k] for i in AX if u[i]) for k in range(32)]
            value=[0]*32
            for a,b in PAIRS:
                if mdown[a][b]:
                    value=add(value,scale(blade((a,b),slashed),mdown[a][b]))
            assert not any(value)
    # Nonzero full tensors and exact annihilation for both plane vectors,
    # all 15 independent barred directions and all possible five-forms.
    counts=[]; live_control=None
    for index in independent:
        A=three_form(mdown,lower(p[index]))
        counts.append(len(A))
        assert A and all(not contract(u,A) for u in plane)
        if live_control is None:
            for i in AX:
                w=[int(j==i) for j in AX]
                other=contract(w,A)
                if other:
                    key,v=next(iter(sorted(other.items())))
                    live_control=dict(tangent=index,axis=i,free_indices=key[0],five_form=key[1],coefficient=str(v))
                    break
    assert live_control is not None
    from E0004_faces import candidates
    choices=candidates()
    excluded=[]
    for i,c in enumerate(choices):
        r0=c["R"].get("R0",0)
        explicit_other=c["b"].get("b0",0)+c["b"].get("b1Np",0)
        if r0==2 or (r0==1 and explicit_other==1 and c["DD_hits"]==0):
            excluded.append(i+1)
    assert excluded==[4,9,10]
    return dict(eta=str(eta),barred_tangents=23,rank_projective_plucker=15,kernel=8,
                active_tangent_indices=list(independent),null_plane_pivots=list(axes),
                arbitrary_five_form_dimension=462,three_form_nonzero_coefficient_counts=counts,
                null_plane_contractions_zero=2*len(independent),off_plane_control=live_control,
                hard_two_effective_internal_r=15,external_slots_forced_to_R0=4,
                degree_two_multisets=len(choices),excluded_one_based_rows=excluded,
                remaining_multisets_before_full_projection=len(choices)-len(excluded))


if __name__=="__main__":
    print(json.dumps(run(),indent=2))
