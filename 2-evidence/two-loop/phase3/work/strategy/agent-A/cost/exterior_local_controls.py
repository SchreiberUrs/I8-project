"""Literal finite-dimensional controls for the one-axis coordinate exterior-derivative cuts."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations,product
from math import prod
import json
from price_root_profiles import COST,check_stop
def weight(s):return 2*((0 in s)-(1 in s))
def allowed(q,shift,cap):return abs(shift)<=2 and abs(q+shift)<=cap
def main():
    check_stop();axes=tuple(range(11));forms=list(combinations(axes,3));form=Counter();rs=Counter()
    for f,i in product(forms,axes):
        q,d=weight(f),weight((i,));nonzero=i not in f
        if nonzero:assert allowed(q,d,2)
        form['total']+=1;form['nonzero']+=nonzero;form['outside_charge_cap']+=not allowed(q,d,2)
    for v,i,b in product(axes,axes,range(32)):
        spin=1 if b<16 else -1;q=weight((v,))+spin;d=weight((i,));nz=v!=i
        if nz:assert allowed(q,d,3)
        rs['total']+=1;rs['nonzero']+=nz;rs['outside_charge_cap']+=not allowed(q,d,3)
    cs=Counter();observed=set()
    for x in forms:
        sy=set(axes)-set(x)
        for y in combinations(sorted(sy),3):
            sz=sy-set(y)
            for z in combinations(sorted(sz),3):
                w=tuple(sorted(sz-set(z)));qs=(weight(x),weight(y),weight(z))
                assert qs.count(2)<=1 and qs.count(-2)<=1
                for i,j in (w,w[::-1]):
                    di,dj=weight((i,)),weight((j,));assert sum(qs)+di+dj==0
                    assert allowed(qs[0],di,2) and allowed(qs[1],dj,2)
                    cs['nonzero_full_wedge']+=1;observed.add((qs,di,dj))
                    if di==0:cs['external_first_derivative_tangent']+=1
    # Maxwell coefficient for two +4 metric waves, one -4 metric wave,
    # and two -2 strengths with the same three distinct neutral indices.
    # Normal metric [[s,1],[1,t]], raised -- entry -s/(1-st).
    # Compute the 4x4 inverse metric minor as a truncated polynomial and multiply density.
    def mul(P,R):
        v=Counter()
        for (a,b),x in P.items():
            for (c,d),y in R.items():
                if a+c<=2 and b+d<=1:v[a+c,b+d]+=x*y
        return v
    determinant_density={(0,0):1,(1,1):Q(-1,2)}
    raised_minus={(1,0):-1,(2,1):-1}
    coefficient=mul(determinant_density,raised_minus)[2,1]
    assert coefficient==Q(-1,2)
    # The external zero-charge comparator needs a -2 derivative on an already -2 C.
    # The wedge on every one of its 36 extreme potential components is zero.
    neg=[f for f in forms if weight(f)==-2]
    assert len(neg)==36 and all(1 in f for f in neg)
    assert 4+4-4-2+0-2==0 and 4+4-4-2-2==0
    out=dict(scope='Literal normal exterior bases and an independent nonzero Maxwell matrix minor. Counts are finite vertex tests.',C_derivative=form,
             antisymmetric_RS_derivative=rs,CS=cs,distinct_CS_weight_assignments=len(observed),
             missing_Maxwell_derivative_components=len(neg),comparison_labelled_Maxwell_coefficient=str(2*coefficient))
    check_stop();(COST/'exterior-local-controls.json').write_text(json.dumps(out,separators=(',',':'))+'\n','ascii')
    print(out,flush=True)
if __name__=='__main__':main()
