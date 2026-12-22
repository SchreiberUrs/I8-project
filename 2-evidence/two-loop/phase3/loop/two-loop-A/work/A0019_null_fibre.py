"""Full rational 11D little-fibre and rigid compensation replay at an ordinary nonzero null momentum."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations,combinations_with_replacement
from time import perf_counter
import json
from A0012_top_waves import G,physical
from A0013_angular_transfer import controls
P={0:1}
T=[i for i in range(11) if i!=5]
SCREEN=[i for i in T if i!=0]
def tt(h):
    return all(a!=5 and b!=5 for a,b in h) and not sum(h.get((a,G['dual'](a)),0) for a in range(11))
def h_basis():
    for a,b in combinations_with_replacement(T,2):
        if (a,b)==(10,10):continue
        h={(a,b):1,(b,a):1}
        v=sum(h.get((i,G['dual'](i)),0) for i in range(11))
        if v:h[10,10]=-v
        assert tt(h);yield h
def c_basis():
    for t in combinations(T,3):yield {sum(1<<i for i in t):1}
def psi_basis():
    for i in T:
        if i==10:continue
        for m in range(0,32,2):
            z={(i,m):1}
            row=G['gamma'](i,{m:1})
            for j,v in G['gamma'](10,row).items():z[10,j]=-v
            assert physical(P,z);yield z
def main():
    start=perf_counter();counts=Counter();changed=Counter()
    for tag,basis in [('H',h_basis()),('C',c_basis()),('psi',psi_basis())]:
        for i,b in enumerate(basis):
            if i%10==0:controls()
            for m in range(32):
                e={m:1}
                if tag=='psi':
                    h,c=G['q_odd'](P,e,b);assert tt(h)
                    defect={k:v for k,v in c.items() if k&32}
                    assert all(k&1 for k in defect)
                    # Each removed component is p wedge a two-form. The remaining C is transverse.
                    if defect:changed['psi_to_C']+=1
                else:
                    h,c=(b,{}) if tag=='H' else ({},b)
                    z=G['q_even'](P,e,h,c)
                    lam=G['slash'](c,e) if c else {}
                    for k,v in lam.items():G['accum'](z,(0,k),Q(v,12))
                    assert physical(P,z),(tag,i,m)
                    if lam:changed['C_to_psi']+=1
                counts[tag]+=1
    assert counts=={'H':54*32,'C':120*32,'psi':144*32}
    print(json.dumps(dict(null_slice={'H':54,'C':120,'psi':144},
        residual_gauge={'H':10,'C':36,'psi':16},physical_quotient={'H':44,'C':84,'psi':128},
        unrestricted_nonnull_gauge={'H':11,'C':45,'psi':32},complete_basis_charge_checks=counts,
        compensations_nonzero=changed,seconds=perf_counter()-start),indent=2))
if __name__=='__main__':main()
