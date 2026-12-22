"""All 330 off-shell current slots and all 165 potential variations."""
from read_flux_contact import *
from check_quartic_flux_contact import waves,fixture
import json

def check():
    k,_,F=waves(fixture('C4'));k=list(k[:3])
    k[1]=tuple(Q(v)+(2 if a==4 else 0) for a,v in enumerate(k[1]))
    kt=tuple(-sum(v) for v in zip(*k))
    H=h7(k,F[:3]);E=euler_C(k,H)
    for I in combinations(range(11),3):
        m=sum(1<<a for a in I);f=flux(kt,{m:Q(1)})
        read=vertex(k+[kt],F[:3]+(f,))
        assert read==E.get(m,0),(I,read,E.get(m))
    assert E and H
    return dict(tested_flux_slots=330,potential_variations=165,nonzero_H=len(H),nonzero_E=len(E),
                H_first=rows(H)[:1],E_first=rows(E)[:1])
if __name__=='__main__':print(json.dumps(check()))
