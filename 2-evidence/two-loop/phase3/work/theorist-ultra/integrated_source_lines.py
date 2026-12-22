"""Unprojected oriented Rarita and derivative-marked mixed currents at a fixed 5|5 partition."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import combinations,combinations_with_replacement,permutations
from math import factorial,prod
from pathlib import Path
import json
import sys
import central_torsion as ct
pf=ct.pf
s,r,b,bc,m=pf.s,pf.r,pf.b,pf.bc,pf.m
HERE=Path(__file__).resolve().parent
INPUTS={"rs_null_flux.py":"24324beac105d9ca7e092eed4959640cdfe3d04d0ffef23f3f34ebc21be17c34",
        "mixed_physical_cut.py":"f848d0b880b78a3d508769b1e85506ef9012fec99c59285f203b0cfd8a6a1e94",
        "bosonic_null_flux.py":"9766c5fe8d9f1d0bdf089b5486cd39ce89c579e85885f49ee665438b8aa65836"}
forms=bc.forms
form_masks=[b.wedge(f)[0] for f in forms]
orders=tuple(permutations(range(5)))
ferminputs=tuple(j for j in range(352) if pf.twice_rs_weight(j)>=3)
mixin=[(b.wedge(I)[0],2*sum(map(pf.vw,I))) for I in combinations(range(11),3) if sum(map(pf.vw,I))>=1]


@lru_cache(maxsize=None)
def rule(sg):
    groups=[]
    for j in range(sg+1):
        groups.append([tuple(1+2*seq.count(i) for i in range(6))
                       for seq in combinations_with_replacement(range(6),j)])
    def moment(points,exp):
        d=sum(points[0])
        return Q(sum(prod(x**k for x,k in zip(p,exp)) for p in points),d**sum(exp))
    def exact(exp): return Q(prod(factorial(x) for x in exp),factorial(5+sum(exp)))
    tests=[(2*i,0,0,0,0,0) for i in range(sg+1)]
    ws=r.cut.solve([[moment(g,e) for g in groups] for e in tests],[exact(e) for e in tests])
    for e in combinations_with_replacement(range(2*sg+2),6):
        if sum(e)==2*sg+1:
            assert sum(w*moment(g,e) for w,g in zip(ws,groups))==exact(e)
    return tuple(zip(ws,groups))


def accum(z,j,a):
    if a: z[j]+=a


@lru_cache(maxsize=None)
def fermcol(mark,axis,j):
    z=defaultdict(int)
    for k,c in r.vertex(forms[mark],j):
        for n,d in r.prop(axis,k): z[n]-=c*d
    return tuple(r.clean(z).items())


@lru_cache(maxsize=None)
def boscol(mark,axis,state):
    return tuple((k,54*c*(-1 if state>0 and k>0 else 1)) for k,c in b.step(form_masks[mark],axis,state))


@lru_cache(maxsize=None)
def mxcol(axis,state,transfer):
    # Four times the signed source before the left vector-spinor pole numerator.
    out=defaultdict(int)
    if state>0:
        if not transfer:
            k,sgn=b.wedge((axis,)+b.items(state))
            if sgn:
                for j,v in r.vertex(b.items(k),32*m.odd_vec+m.odd_mask): out[j]+=sgn*v
    else:
        u,v=b.sym_indices(state)
        for a,d in (((u,v),(v,u)) if u!=v else ((u,v),)):
            for w in range(11):
                t=r.dual(w)
                if transfer:
                    if axis==r.dual(d):
                        for n,c in r.blade((t,a,m.odd_vec),m.odd_mask): out[32*w+n]+=2*c
                    if d==r.dual(m.odd_vec):
                        for n,c in r.blade((t,axis,a),m.odd_mask): out[32*w+n]+=2*c
                else:
                    for z,c in r.blade((d,axis),m.odd_mask):
                        for n,g in r.blade((t,a,m.odd_vec),z): out[32*w+n]+=c*g
    return tuple(r.clean(out).items())


def mixed(o,nodes,d,initial):
    z={initial:1}
    mark=o.index(4)
    for j in range(4,-1,-1):
        if not z: break
        nxt=defaultdict(int)
        if j==mark:
            tmp=defaultdict(int)
            for state,c in z.items():
                for k,v in mxcol(4,state,True): tmp[k]+=d*c*v
                for axis,x in nodes[j+1]:
                    for k,v in mxcol(axis,state,False): tmp[k]+=x*c*v
            for state,c in tmp.items():
                if c:
                    for axis,x in nodes[j]:
                        for k,v in r.prop(axis,state): nxt[k]+=x*c*v
        elif j>mark:
            for state,c in z.items():
                for axis,x in nodes[j if state<0 else j+1]:
                    for k,v in boscol(o[j],axis,state): nxt[k]+=x*c*v
        else:
            for state,c in z.items():
                for axis,x in nodes[j]:
                    for k,v in fermcol(o[j],axis,state): nxt[k]+=x*c*v
        z=r.clean(nxt)
    return z


def sum_rarita(os):
    total=defaultdict(Q)
    for w,points in rule(2):
        acc=defaultdict(int)
        d=sum(points[0])
        for o in os:
            for point in points:
                for state in ferminputs:
                    for k,c in r.chain(o,forms,point,state).items(): acc[k,state]+=c
        for k,c in acc.items(): total[k]+=w*c/((-4)**5*81**6*d**5)
    return r.clean(total)


def sum_marked(os):
    total=defaultdict(Q)
    for w,points in rule(3):
        acc=defaultdict(int)
        d=sum(points[0])
        for o in os:
            for point in points:
                routed=r.cut.routed(o,point)
                nodes=[tuple((i,x) for i,x in enumerate(v) if x)+((10,1),) for v in routed]
                for I,tw in mixin:
                    z=mixed(o,nodes,d,I)
                    du,sg=b.lowered(I)
                    for k,c in z.items():
                        shift=tw-pf.twice_rs_weight(k)
                        if shift==11:
                            for i,a in enumerate(routed[5]):
                                f,sg2=b.wedge((i,)+b.items(du))
                                if sg2: acc[k,f]+=a*c*sg*sg2
                        elif shift==9:
                            f,sg2=b.wedge((10,)+b.items(du))
                            if sg2: acc[k,f]+=c*sg*sg2
        for k,c in acc.items(): total[k]+=w*c/(324**5*d**6)
    return r.clean(total)


def save(name,z,os):
    payload={"orders":len(os),"components":[(i,j,str(c)) for (i,j),c in sorted(z.items())]}
    path=HERE/name
    path.write_text(json.dumps(payload,separators=(',',':'))+'\n',encoding='utf-8')
    print(name,len(z),sha256(path.read_bytes()).hexdigest(),flush=True)


def main():
    for name,h in INPUTS.items():
        assert sha256((HERE/name).read_bytes()).hexdigest()==h
    os=orders if '--all' in sys.argv else orders[:1]
    tag='labelled' if len(os)>1 else 'ordered'
    for name,fn in (('rarita',sum_rarita),('marked',sum_marked)):
        if '--only-marked' in sys.argv and name!='marked': continue
        z=fn(os)
        if name=='rarita':
            target=Q(24448,945*1024) if len(os)>1 else Q(5504,2835*1024)
            assert z[289,47]==target
        print(tag,name,len(z),next(iter(z.items())),flush=True)
        if '--save' in sys.argv: save(tag+'-'+name+'.json',z,os)


if __name__=='__main__':
    main()
