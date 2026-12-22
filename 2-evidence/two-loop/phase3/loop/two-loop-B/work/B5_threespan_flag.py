"""Nonzero reduction of the physical alternating W14 flag to a genuine three-span."""
import json
import numpy as np
from B5_sixplane_11_sizes import ARCH
import seven_first_jet_flag as F
from geometric_trace_map import rr
P=F.p
def run(s):
    rng=np.random.default_rng(s)
    r=next(r for r in range(P) if r*r%P==P-1)
    la=np.array([[1,r,0,0,0,0,0],[0,0,1,r,0,0,0]],dtype=np.int64)
    for _ in range(7):
        v=rng.integers(0,P,7);d=int(v@v%P)
        if d:la=(la-2*np.outer(la@v%P,v)*pow(d,-1,P))%P
    assert not np.any(la@la.T%P)
    assert len(rr(np.array([la[0]**2,la[0]*la[1],la[1]**2])%P,P)[1])==3
    z=np.zeros((4,14),dtype=np.int64);z[:2,::2]=la;z[2:,1::2]=la
    j=np.kron(np.eye(7,dtype=np.int64),F.F.K.J2)
    for _ in range(3):
        k=F.F.ker(z@j);z=np.vstack((z,rng.integers(0,P,len(k))@k%P))
    cfg=json.loads((ARCH/'seven-first-jet-flag.json').read_bytes())['records'][0]['config']
    return F.value(cfg,F.tables(z))
if __name__=='__main__':
    for s in (77631,77632,77633):print(s,run(s),flush=True)
