"""Replay the 358 by 358 selected independent-flag hook minor."""
import json
import numpy as np
import B5_raw_bridges as B
import B5_raw_fourbridges as D
def run():
    rec=json.loads((B.A.root/'B5-raw-hook-bridges-250.json').read_bytes())
    fn,n=D.setup_two();piv=[];det=1
    for i,(s,k,d) in enumerate(rec['pivots']):
        ms,l,z=B.sample(s);v=fn(l,z,ms[B.emap.T]).astype(np.int64)
        for j,a in enumerate(piv):
            if v[j]:v=(v-v[j]*a)%B.P
        assert int(v[i])==d and d
        piv.append(v*pow(d,-1,B.P)%B.P);det=det*d%B.P
    print('raw hook minor',n,det,flush=True)
    return n,det
if __name__=='__main__':run()
