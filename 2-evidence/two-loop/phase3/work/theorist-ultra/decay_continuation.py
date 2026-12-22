"""Real future null curve to the released split rank-six fixture, with exact tensor-period checks."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from pathlib import Path
from math import prod
import hashlib,json,sys
HERE=Path(__file__).resolve().parent
TRACK=HERE.parents[1]/'loop'/'two-loop-B'/'work'
# A unimodular upper change makes the selected + coordinate nonzero on every external leg.
def lor(v):
    a,b,c=[v[i] for i in (0,1,3)];d,e,f=[v[i] for i in (5,6,8)]
    up=(a+2*b+4*c,b,c);dn=(d,e-2*d,f-4*d)
    # Target spatial entries are (real, i*imag, real, i*imag). Store the real factors.
    return (up[0],dn[0],F(up[1]-dn[1],2),F(up[1]+dn[1],2),
            F(up[2]-dn[2],2),F(up[2]+dn[2],2))
O=(3,5)
def future(v,t):
    A,B,x,y,z,w=lor(v);assert A
    d=abs(A)
    a=1 if A>0 else t
    # At t=i choose d*a*b equal to the prescribed Lorentzian complex components.
    b=([F(x,d),t*F(y,d),F(z,d),t*F(w,d)] if A>0
       else [-t*F(x,d),F(y,d),-t*F(z,d),F(w,d)])
    return (d*a*a,d*sum(x*x for x in b),*(d*a*j for j in b))
def L2(p):return 2*(p[0]*p[1]-sum(t*t for t in p[2:]))
def addvec(v,w):return tuple(a+b for a,b in zip(v,w))
def allsubs(legs):
    sums=[(0,)*6]
    for leg in legs:sums+= [addvec(v,leg) for v in sums]
    return sums
def future_values(legs,t):
    ws=[future(v,t) for v in legs]
    assert all(L2(v)==0 and v[0]>0 for v in ws)
    subs=allsubs(ws)
    assert all(L2(v)>0 for mask,v in enumerate(subs) if mask.bit_count()>=2)
    return subs
def run():
    site=json.loads((TRACK/'B21-site.json').read_bytes());allp=site['momenta']
    # Choose a metric as the amputated root. Momentum labels on the remaining eight stay distinct.
    root=0;legs=allp[1:];target=allsubs(list(map(lor,legs)))
    masks=[k for k in range(256) if 2<=k.bit_count()<=7]
    ij=list(combinations_with_replacement(range(6),2));n=len(ij)+1
    nodes=list(range(1,22));z=[t*t for t in nodes]
    weights=[prod((F(-1-b,a-b) for b in z if b!=a),start=F(1)) for a in z]
    got={k:[F(0)]*n for k in masks}
    for t,c in zip(nodes,weights):
        subs=future_values(legs,t)
        for k in masks:
            p=subs[k];m=L2(p);v=c*m**9
            for h,(i,j) in enumerate(ij):
                got[k][h]+=v*p[i]*p[j]/(t if ((i in O)^(j in O)) else 1)
            got[k][-1]+=v*m
    values=[]
    for k in masks:
        v=target[k]
        mass=2*(v[0]*v[1]-sum((-1 if i in O else 1)*v[i]**2 for i in range(2,6)))
        raw=[sum(legs[b][j] for b in range(8) if k>>b&1) for j in range(11)]
        assert mass==2*sum(raw[i]*raw[j] for i,j in ((0,5),(1,6),(3,8))) and mass
        # Two odd components acquire i^2=-1 at the target; one odd is compared after stripping i.
        desired=[mass**9*v[i]*v[j]*(-1 if i in O and j in O else 1) for i,j in ij]+[mass**10]
        assert got[k]==desired,(k,v,mass)
        values.append([str(x) for x in desired])
    q=target[-1];r=lor(allp[root]);assert all(a+b==0 for a,b in zip(q,r))
    root_masses=[str(L2(future_values(legs,t)[-1])) for t in (1,2,3)]
    receipt=dict(cases=len(masks)*n,channels=len(masks),real_nodes=nodes,first_three_virtual_squares=root_masses,
                 signed_target_period_tensors_sha256=hashlib.sha256(json.dumps(values).encode()).hexdigest(),
                 source_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),TRACK/'B21-site.json')})
    print(json.dumps(receipt,indent=2))
    if '--save' in sys.argv:(HERE/'decay-continuation.json').write_text(json.dumps(receipt,indent=2)+'\n',encoding='ascii')
if __name__=='__main__':run()
