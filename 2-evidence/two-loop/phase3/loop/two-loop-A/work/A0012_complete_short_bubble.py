"""Complete physical and FP short bubbles for a common ten-external-CS long path.
Compare transverse form sectors using unreduced ordinary tensors in the same Witt
frame. The CS epsilon volume, metric trace subtraction and internal path roles
are kept explicit. No measurement of other long paths is implied.
"""
from A0012_actual_fp_period import *
from A0012_integer_jets import rawCS
from A0012_boson_response import stress,trh,dualmask,inner,lower
from fractions import Fraction as F
def wave(v):
    z={0:1}
    for u in v:z=exterior(z,vec(u))
    return z
def hpair(x,y):
    return sum(v*y.get((G['dual'](i),G['dual'](j)),0) for (i,j),v in x.items())-F(trh(x)*trh(y),9)
def values(q,k,C):
    l=add(q,scale(-1,k));Fl=exterior(vec(q),C)
    # Two form vertices receive q,k at one end and -q,-k at the other.
    V=rawCS(C,q,k);P=free()[0]
    cs=tracepair(P@V,P@V.T)
    # H source is one half of the polarized cross-stress. The graviton
    # numerator in EH units is 2 times the trace-reversed identity.
    H=[stress(Fl,exterior(vec(k),{m:1})) for m in M3];hc=F()
    for i,m in enumerate(M3):
        dm,sg=dualmask(m);hc+=F(sg,2)*hpair(H[i],H[IX3[dm]])
    V=pmat(Fl);W=fm(Fl)
    rs=tracepair(V@rawN(k),V@rawN(l));fp=tracepair(W@slash(k),W@slash(l))
    return [cs,hc,rs,fp]
def main():
    q=unit(11,10);u=[add(unit(11,j),unit(11,5+j)) for j in range(5)];k=u[0]
    A=wave(u[:3]);B=wave(u[1:4]);norm=inner(A,lower(A))
    assert norm==inner(B,lower(B))==8
    v=values(q,k,A);w=values(q,k,B)
    d=[F(x-y,2*norm) for x,y in zip(v,w)]
    # k^2 q^2=2. Remove the differing physical inverse and vertex units.
    cs,hc,rs,fp=d;rs/=F(4*81)**2;fp/=12**2
    total=rs-2*fp-cs-2*hc
    print(json.dumps(dict(transverse_containing_k=list(map(str,v)),transverse_orthogonal_to_k=list(map(str,w)),
        raw_anisotropy=list(map(str,d)),local_anisotropy=dict(CS=str(cs),metric_form=str(hc),Majorana=str(rs),FP=str(fp)),
        relative_bubble_terms_in_Majorana_sign=list(map(str,(rs,-2*fp,-cs,-2*hc))),
        summed_anisotropy=str(total),ratio_to_physical_RS=str(total/rs),
        scope='unmarked theta, bare ends and short lines, external C at each end of the short bubble. Majorana loop determinant sign is the common unit; two mixed metric/form assignments and complex commuting FP weight accounted for. Long C line and its external couplings common.'),indent=2))
if __name__=='__main__':main()
