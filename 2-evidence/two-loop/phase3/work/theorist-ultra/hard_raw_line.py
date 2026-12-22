"""One hard-centre ordinary field line, full covariant endpoints and exact normal derivatives."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations
from math import lcm
from hashlib import sha256
import hard_field_transfer as ff
sf,pf,hc,B,ct,s,r=ff.sf,ff.pf,ff.hc,ff.B,ff.ct,ff.s,ff.r
normal=((10,1),)
PINS={"hard_field_transfer.py":"b67e2b23b13b4a9a175c74d6648ac29fb863d20431a02fc7d44c4fa6bd2d2251",
      "screen_fock.py":"d2ecb1489c260d2e9f110e8f72e51d8fdf25f44f0afc71ce624381fe3ba696e4"}


def integral_coords(z):
    d=lcm(*(Q(a).denominator for a in z.values()))
    return tuple((j,int(a*d)) for j,a in z.items()),d


def sparse(z):
    return tuple((i,c) for i,c in enumerate(z) if c)


@lru_cache(maxsize=128)
def route(h,o,point):
    d=sum(point)
    partial=[(0,)*5]
    for i in o: partial.append(tuple(x+y for x,y in zip(partial[-1],h[i])))
    mean=[sum(x*y for x,y in zip(point,coord)) for coord in zip(*partial)]
    return [sparse(tuple(d*x-b for x,b in zip(v,mean))) for v in partial]


@lru_cache(maxsize=None)
def bcol(F,axis,state):
    out=defaultdict(int)
    for f,c in F:
        for k,y in B.step(f,axis,state):
            out[k]+=(-1 if state>0 and k>0 else 1)*c*y
    return tuple(r.clean(out).items())


@lru_cache(maxsize=None)
def vcol(F,state):
    z=defaultdict(int)
    for f,c in F:
        for j,a in r.vertex(B.items(f),state): z[j]+=a*c
    return tuple(r.clean(z).items())


@lru_cache(maxsize=None)
def mcol(psi,axis,state,ext_h):
    out=defaultdict(int)
    if state>0:
        if not ext_h:
            f,sign=B.wedge((axis,)+B.items(state))
            if sign:
                for j,a in psi:
                    for k,c in r.vertex(B.items(f),j): out[k]+=a*c*sign
    else:
        u,v=B.sym_indices(state)
        for a,d in (((u,v),(v,u)) if u!=v else ((u,v),)):
            for field,c in psi:
                vec,mask=divmod(field,32)
                for w in range(11):
                    t=r.dual(w)
                    if ext_h:
                        if axis==r.dual(d):
                            for k,b in r.blade((t,a,vec),mask): out[32*w+k]+=2*c*b
                        if d==r.dual(vec):
                            for k,b in r.blade((t,axis,a),mask): out[32*w+k]+=2*c*b
                    else:
                        for k,b in r.blade((d,axis),mask):
                            for n,e in r.blade((t,a,vec),k): out[32*w+n]+=c*b*e
    return tuple(r.clean(out).items())


def lin(z,nodes,col):
    out=defaultdict(int)
    for j,c in z.items():
        for axis,a in nodes:
            for k,b in col(axis,j): out[k]+=c*a*b
    return r.clean(out)


def bos(z,F,L,R):
    out=defaultdict(int)
    for j,c in z.items():
        for axis,a in (L if j<0 else R):
            for k,b in bcol(F,axis,j): out[k]+=c*a*b
    return r.clean(out)


def integer_calculate(h,fields,order,point,source,start_odd=False):
    d=sum(point); nodes=route(h,order,point)
    den=1; degree=0; odd=start_odd
    if odd:
        z=lin({source:1},nodes[-1],r.prop)
        deriv=lin({source:1},normal,r.prop)
        den=81; degree=1
    else:
        z={source:1}; deriv={}
    for pos in range(4,-1,-1):
        i=order[pos]; kind,F,fd=fields[i]
        L,R=nodes[pos:pos+2]
        if kind:
            assert not odd
            fixed=tuple((j,d*a) for j,a in enumerate(h[i]) if a)
            def cur(Z,right,external):
                v=lin(Z,right,lambda a,k:mcol(F,a,k,False))
                if external: v=s.add((1,v),(1,lin(Z,fixed,lambda a,k:mcol(F,a,k,True))))
                return v
            J=cur(z,R,True)
            dJ=s.add((1,cur(deriv,R,True)),(1,cur(z,normal,False)))
            deriv=s.add((1,lin(dJ,L,r.prop)),(1,lin(J,normal,r.prop)))
            z=lin(J,L,r.prop); den*=324*fd; degree+=2; odd=True
        elif odd:
            V=lambda Z:r.operate(Z,lambda k:vcol(F,k))
            J=V(z)
            deriv=s.add((1,lin(V(deriv),L,r.prop)),(1,lin(J,normal,r.prop)))
            z=lin(J,L,r.prop); den*=-324*fd; degree+=1
        else:
            deriv=s.add((1,bos(deriv,F,L,R)),(1,bos(z,F,normal,normal)))
            z=bos(z,F,L,R); den*=6*fd; degree+=1
    return z,deriv,den,degree


def calculate(h,fields,order,point,source,start_odd=False):
    z,deriv,den,degree=integer_calculate(h,fields,order,point,source,start_odd)
    d=sum(point)
    return ({j:Q(c,den*d**degree) for j,c in z.items()},
            {j:Q(c,den*d**(degree-1)) for j,c in deriv.items()})


def prepare(j,ori,axis):
    h,slots,_=hc.row(j,ori,axis)
    return h,[(t,*integral_coords(X if t else s.derivative(x+(0,)*6,X,1))) for x,(t,X) in zip(h,slots)]


def direct_compare(h,slots,o,point,src):
    ns=[tuple(Q(dict(X).get(i,0),sum(point)) for i in range(11)) for X in route(h,o,point)]
    nn=(Q(0),)*10+(Q(1),)
    z={src:Q(1)}; slope={}; odd=False
    for j in reversed(range(5)):
        i=o[j]; t,X=slots[i]; L,R=ns[j:j+2]; H=h[i]+(0,)*6
        if t:
            zero=(Q(0),)*11
            # Mixed step has one L and either single R or single external h.
            slope=s.add((1,ff.mix(slope,X,H,L,R)),(1,ff.mix(z,X,H,nn,R)),(1,ff.mix(z,X,zero,L,nn)))
            z=ff.mix(z,X,H,L,R); odd=True
        else:
            F=s.derivative(H,X,1)
            action=(lambda a,l,r:s.spin(a,F,l)) if odd else (lambda a,l,r:s.bos(a,F,l,r))
            slope=s.add((1,action(slope,L,R)),(1,action(z,nn,nn)))
            z=action(z,L,R)
    return z,slope


def integrate(h,fs,subset,src,selected=None,start_odd=False):
    total=[{},{}]; counts=[0,0]
    for o in permutations(subset):
        comp=[defaultdict(Q),defaultdict(Q)]
        for p,w in r.cut.quadrature() if selected is None else selected:
            ys=calculate(h,fs,o,p,src,start_odd)
            for j,z in enumerate(ys):
                for k,c in z.items(): comp[j][k]+=w*c
        for j,z in enumerate(comp):
            Z=r.clean(z)
            counts[j]+=bool(Z); total[j]=s.add((1,total[j]),(1,Z))
    return total,counts


if __name__=="__main__":
    import sys
    for n,hsh in PINS.items(): assert sha256((pf.HERE/n).read_bytes()).hexdigest()==hsh
    h,fs=prepare(0,0,0); _,slots,_=hc.row(0,0,0)
    src=14; point=(1,2,3,4,5,6)
    for o in ((0,2,8,4,5),(1,6,9,3,7),(9,3,1,7,6),(2,3,9,6,7)):
        v=calculate(h,fs,o,point,src)
        assert v==direct_compare(h,slots,o,point,src)
        print("raw source",src,"ordering",o,[(len(z),list(z.items())[:2]) for z in v],flush=True)
    if "--integrate" in sys.argv:
        for o in ((0,2,8,4,5),(1,6,9,3,7)):
            # Strict output on the mixed line can have degree six; only its derivative uses this rule.
            Z,c=integrate(h,fs,o,src,r.cut.quadrature())
            print("full labelled derivative",o,src,c[1],sorted(Z[1].items()),flush=True)
