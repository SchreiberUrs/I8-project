"""Direct field-strength weight of the compensated spin-plus-neutral variation.

Work on each horizontal unit polarization of every neutral slot, both
charged orientations and all four spin axes. This tests the full linear
map before combining any fixture weights.
"""
from collections import Counter
from fractions import Fraction as Q
from time import perf_counter
import json
from A0012_onepoint_upper import chart,add,sparse,form,G
from A0012_upper_payload import spinwave
from A0012_onepoint_contact import sector
from A0012_rigid_compensation import compensated
from A0012_mixed_response import Pop,inv,mul,sums,exterior,raised,cs_source,hact,trh,divergence,selfdot
from A0012_cut_bridge import interior
from A0019_nine_forms import weight
from A0013_angular_transfer import controls


def main():
    st=perf_counter();H,V,P=chart()
    raw=Counter();field=Counter();natural=Counter();checks=0;cmp=Counter();high=[]
    proj={}
    for ori in (0,1):
        for axis in range(4):
            s=9-ori
            base=spinwave(H,V,P,ori,axis)
            psi={divmod(k,32):v for k,v in base.items()}
            _,ph,g=sector(P,H,V,ori,axis)
            fh=ph['H'];hp={(i,j):v for (a,b),v in fh.items() for i,j in ((a,b),(b,a))}
            fs=exterior(raised(P[s]),ph['C'])
            for i in range(8):
                controls()
                for a in range(4):
                    pot=form(H[i],tuple(int(j==a) for j in range(5)))
                    p=add(P[s],P[i])
                    fi=exterior(raised(P[i]),pot[1][1])
                    par=compensated(P[i],pot).get('susy',{})
                    J=mul(-Q(1,4),Pop(fi,base))
                    si=mul(-1,inv(p,J)) if J else {}
                    ch=G['q_odd'](sparse(p),{0:1},{divmod(k,32):v for k,v in si.items()})[1]
                    pr=G['q_odd'](sparse(P[s]),par,psi)[1]
                    lie=interior(g['diff'],fi)
                    C=sums((1,ch),(-1,pr),(-1,lie))
                    Y=exterior(raised(p),C)
                    k=sums((Q(trh(hp),2),fi),(-1,hact(hp,fi)))
                    pj=sums((1,cs_source(fi,fs)),(1,divergence(p,k)))
                    A=mul(-1/selfdot(p),pj)
                    Z=exterior(raised(p),A)
                    checks+=1
                    for m in C:raw[weight(m)]+=1
                    for m in Y:field[weight(m)]+=1
                    for m in Z:natural[weight(m)]+=1
                    cmp[(Y==Z,Y==mul(-1,Z))]+=1
                    hi={m:v for m,v in Y.items() if weight(m)>-1}
                    if hi:
                        high.append([ori,axis,i,a,[(m,str(v)) for m,v in list(hi.items())[:2]]])
    print(json.dumps(dict(checks=checks,potential_weights=raw,field_strength_weights=field,
        ordinary_boson_response_weights=natural,coincidence={str(k):v for k,v in cmp.items()},
        high_cases=len(high),high_examples=high[:8],seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
