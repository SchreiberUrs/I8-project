"""Physical free action of the background Killing seed on the two charged recoil probes."""
from itertools import combinations
from fractions import Fraction as Q
from collections import Counter,defaultdict
from hashlib import sha256
import json,numpy as np
import hard_raw_line as raw
from hard_covector import rank
s,r,ct,hc=raw.s,raw.r,raw.ct,raw.hc
G=hc.G
def oldspin(D):
    back={next(iter(hc.Jspin(i))):(i,next(iter(hc.Jspin(i).values()))) for i in range(32)}
    return {(a,back[m][0]):Q(c,back[m][1])*(-1 if a==10 else 1) for k,c in D.items() for a,m in [divmod(k,32)]}
def physical(k,H,C):
    n=hc.screen(k);p={i:x for i,x in enumerate(k) if x};nc=hc.iota(n,C)
    c=s.add((1,C),(-1,G["formwed_vec"](p,nc)))
    # P^a_b = delta^a_b - k^a n_b; n has five lower components.
    u={i:sum(n[j]*H.get((j,i),0) for j in range(5)) for i in range(11)};w=sum(n[j]*u[j] for j in range(5))
    h=r.clean({(i,j):H.get((i,j),0)-p.get(i,0)*u[j]-p.get(j,0)*u[i]+p.get(i,0)*p.get(j,0)*w for i in range(11) for j in range(i,11)})
    return h,c
def image(v,o):
    # Inverse of the simple charged Lorentz rotation acting on the fixed top ghost.
    B={1<<(5+i)|1<<9:Q(x,2) for i,x in enumerate(v) if x}
    ep=G["spinadd"]((1,{0:1}),(-1,G["slash"](B,{0:1})))
    result=defaultdict(Q);info=[];h=hc.geom()
    for axis in range(4):
        z=hc.exceptional(o,axis);b,sid=8+o,9-o
        p={i:x for i,x in enumerate(h[b]) if x};assert not G["q_even"](p,ep,{},z[b][1])
        p={i:x for i,x in enumerate(h[sid]) if x}
        psi=oldspin(z[sid][1]);X=G['q_odd'](p,ep,psi);Y=physical(h[sid],*X)
        assert not any(physical(h[sid],*G['q_odd'](p,{0:1},psi)))
        info.append(tuple(len(a) for a in Y))
        for j,c in z[b][1].items():
            for typ,source in enumerate(Y):
                for k,value in source.items():result[j,typ,k]+=c*value
    return r.clean(result),info
def main():
    for path,pin in hc.PINS.items():assert sha256(path.read_bytes()).hexdigest()==pin
    R=[(1,-2,0,0),(0,1,-1,0),(0,3,0,-2)]
    v=json.loads((hc.HERE/'clebsch-regular-detector.json').read_text())['charged_recoil']['covector']
    for o in range(2):
        full,info=image(v,o);M=[image(x,o)[0] for x in R];keys=sorted(set().union(*M))
        p=1009;a=np.array([[(Q(row.get(k,0)).numerator*pow(Q(row.get(k,0)).denominator,-1,p))%p for k in keys] for row in M],np.int64)
        print("orientation",o,"four-axis H,C component counts",info,"trace binary slots",len(full),"rank as rho varies",rank(a,p),flush=True)
if __name__=='__main__':main()

