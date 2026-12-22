"""Separate the surviving 3330 Bose orbits at individual five-dimensional
emitter charts. Identify a reduced exact-evaluation problem; finite-field
zeros here are diagnostic only."""
import A0010_top3330 as top
import A0010_totalcontact as C
from A0010_native import enable
import json
def run():
    enable();top.controls();top.cut.alpha={3:3,4:0,5:0,6:0}
    out={}
    def audit(L,R,tests):
        forms,oms=C.features(L,R);sc=C.scalars(oms);_,rs=C.plan()
        z=C.np.zeros((1,9),dtype=C.np.int64);ks=[]
        for n,(b,idx,cc,table) in enumerate(rs):
            if not any(C.np.any(qs[b]) for k,qs in tests):continue
            v=C.oneorbit(b,n,forms,sc,tests)[0]
            if v:
                ks.append([b,idx,v,list(cc)])
                z=(z+v*C.np.array(cc))%C.P
        out[key]=ks
        return z
    top.allcols=audit
    for j,i,th in [(4,5,1),(4,3,1),(3,4,1),(3,0,1)]:
        key=f'{j}-{i}-{th}';top.one(j,i,th,top.shortlist(j,th,0))
    return out
if __name__=='__main__':print(json.dumps(run(),indent=2))

