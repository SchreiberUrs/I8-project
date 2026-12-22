"""Single-plane Cayley recoil for the two protected A19 projectors."""
from fractions import Fraction as Q
from itertools import combinations
from math import prod
from random import Random
from time import perf_counter
import json
from A0019_upper_pencil import upper_rows,ip,add,sc,compact,chart,P,sha,controls

DEG=30
CUTS=[I for k in range(2,6) for I in combinations(range(10),k) if k!=5 or 0 in I]
def mod(x):
    x=Q(x);return x.numerator*pow(x.denominator,-1,P)%P
def directions(G,ids,split,rng,basis=None,degree=DEG):
    zero=[0]*5
    q=add(*(ids[i] for i in split))
    anchor=next(x for x in ids if ip(x,q,G))
    def sample():
        x=[rng.randint(-8,8) for _ in q]
        return compact(add(x,sc(-ip(x,q,G)/ip(anchor,q,G),anchor)))
    a,b=(sample(),sample()) if basis is None else basis
    delta=ip(a,a,G)*ip(b,b,G)-ip(a,b,G)**2
    if not delta or not mod(delta):return
    def K(v):return add(sc(ip(b,v,G),a),sc(-ip(a,v,G),b))
    assert not any(K(q)) and all(not any(add(K(K(K(v))),sc(delta,K(v)))) for v in ids)
    polys=[]
    for I in CUTS:
        x=add(zero,*(ids[i] for i in I if i in split));y=add(zero,*(ids[i] for i in I if i not in split))
        z=add(x,y);m=ip(z,z,G)
        polys.append((m,4*ip(K(x),y,G),m*delta+4*ip(K(K(x)),y,G)))
    co=[list(map(mod,v)) for v in polys]
    if any(not any(x) for x in co):return
    ws=[w for w in range(1,degree+101) if (1+mod(delta)*w*w)%P and all((x+w*y+w*w*z)%P for x,y,z in co)][:degree+1]
    assert len(ws)==degree+1
    wsprod=prod(ws);lag=[Q(wsprod,w*prod(v-w for v in ws if v!=w)) for w in ws]
    assert [sum(c*w**k for c,w in zip(lag,ws)) for k in range(degree+1)]==[1]+[0]*degree
    return dict(split=list(split),a=a,b=b,delta=str(delta),nodes=ws,
        exceptional_at_center=[list(I) for I,c in zip(CUTS,polys) if not c[0]],
        numerator_coefficients_sha256=sha([[str(q) for q in v] for v in polys]),
        lagrange_sha256=sha([str(x) for x in lag]),channel_tests=len(ws)*len(CUTS))
def main():
    st=perf_counter();g,h,x1,x2,scale,slopes,lam=upper_rows()
    ids=chart()[0];rows=[]
    for j,(i,s,t,G) in enumerate(slopes):
        controls();rng=Random(20913+j);split=(0,2,4,7)
        for attempt in range(200):
            if attempt>=2:split=tuple(sorted(rng.sample(range(10),4)))
            v=directions(G,ids,split,rng)
            if v:break
        assert v
        rows.append(dict(root=i,s=str(s),t=str(t),outer_weight=str(lam[j]),attempt=attempt+1,**v))
    print(json.dumps(dict(prime=P,harmonics=15,nodes_per_slope=31,slopes=len(slopes),
        elementary_upper=2*len(slopes)*31*231*8*2,channel_tests=sum(x['channel_tests'] for x in rows),
        rows=rows,seconds=perf_counter()-st),indent=2))
if __name__=='__main__':main()
