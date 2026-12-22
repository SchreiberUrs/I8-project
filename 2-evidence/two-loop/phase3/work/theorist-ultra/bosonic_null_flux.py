"""Strict paired graviton/three-form transfer through five physical lower flux waves."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import combinations,permutations
from pathlib import Path
import sys
import rs_null_flux as r

HERE=Path(__file__).resolve().parent
PIN="24324beac105d9ca7e092eed4959640cdfe3d04d0ffef23f3f34ebc21be17c34"
full=(1<<11)-1
axes=tuple(range(11))
metric=[(i,i+5) for i in range(5)]+[(10,10)]


@lru_cache(maxsize=None)
def items(mask):
    return tuple(i for i in axes if mask>>i&1)


@lru_cache(maxsize=None)
def wedge(seq):
    if len(seq)!=len(set(seq)):
        return 0,0
    return sum(1<<i for i in seq),(-1)**sum(a>b for k,a in enumerate(seq) for b in seq[k+1:])


@lru_cache(maxsize=None)
def lowered(mask):
    return wedge(tuple(r.dual(i) for i in items(mask)))


def inner(a,b):
    d,s=lowered(a)
    return s if b==d else 0


def interior(axis,seq):
    j=r.dual(axis)
    if j in seq:
        i=seq.index(j)
        m,c=wedge(seq[:i]+seq[i+1:])
        return ((m,(-1)**i*c),)
    return ()


def sym(i,j):
    i,j=sorted((i,j))
    return -(11*i+j+1)


def sym_indices(state):
    return divmod(-state-1,11)


@lru_cache(maxsize=None)
def step(f,axis,state):
    # All local maps are scaled by 6. The right derivative is -p_R; the left is +p_L.
    # H states store one symmetric matrix entry (also its transpose off the diagonal).
    # C states store one exterior monomial in the metric-identified Witt basis.
    out=defaultdict(int)
    F=cells=items(f)
    if state>0:
        raw,sgn=wedge((axis,)+items(state))
        if not sgn:
            return ()
        fc=items(raw)
        for i,u in enumerate(F):
            a=f^(1<<u)
            match,sign=lowered(a)
            for j,v in enumerate(fc):
                if match==(raw^(1<<v)):
                    value=-6*sgn*sign*(-1)**(i+j)
                    out[sym(u,v)]+=value*(1+int(u==v))
        scalar=4*sgn*inner(f,raw)
        if scalar:
            for u,v in metric:
                out[sym(u,v)]+=scalar
        # Choose the top exterior volume (e0,...,e4,f0,...,f4,n) to be +1.
        b,bs=wedge(F+fc)
        if bs:
            comp=full^b
            c,cs=lowered(comp)
            orient=wedge(items(comp)+items(b))[1]
            out[c]-=6*sgn*bs*cs*orient
    else:
        u,v=sym_indices(state)
        pairs=((u,v),(v,u)) if u!=v else ((u,v),)
        Tr=sum(int(a==r.dual(b)) for a,b in pairs)
        for m,c in interior(axis,F):
            out[m]-=3*Tr*c
        for a,b in pairs:
            if r.dual(b) not in F:
                continue
            j=F.index(r.dual(b))
            seq=F[:j]+(a,)+F[j+1:]
            mask,c=wedge(seq)
            if c:
                for m,d in interior(axis,items(mask)):
                    out[m]+=6*c*d
    return tuple((k,c) for k,c in out.items() if c)


def act(z,f,left,right,normal=False,cs_degree=None):
    out=defaultdict(int)
    for (state,cs),value in z.items():
        terms=((10,1),) if normal else enumerate(left if state<0 else right)
        for axis,a in terms:
            if not a: continue
            for k,b in step(f,axis,state):
                d=cs+int(k>0 and state>0)
                if cs_degree is None or d<=cs_degree:
                    out[k,d]+=a*value*b
    return r.clean(out)


def chain(order,forms,point,initial):
    nodes=r.cut.routed(order,point)
    value={(initial,0):1}
    slope={}
    for j in range(4,-1,-1):
        f,orientation=wedge(forms[order[j]])
        assert orientation==1
        lr=(f,nodes[j],nodes[j+1])
        nxt=defaultdict(int,act(slope,*lr))
        for k,v in act(value,*lr,normal=True).items(): nxt[k]+=v
        slope=r.clean(nxt)
        if j: value=act(value,*lr)
    return slope


def normalized(z,point):
    return {k:Q(v,6**5*sum(point)**4) for k,v in z.items()}


def integral(orders,initial):
    forms=r.forms_for((1,2,3,4,0))
    rule=r.cut.quadrature()
    out=defaultdict(Q)
    for order in orders:
        for point,w in rule:
            for k,v in normalized(chain(order,forms,point,initial),point).items():
                out[k]+=w*v
    return r.clean(out)


def main():
    assert sha256((HERE/'rs_null_flux.py').read_bytes()).hexdigest()==PIN
    forms=r.forms_for((1,2,3,4,0))
    o=tuple(range(5)); p=(1,2,3,4,5,6)
    for I in combinations(range(5),3):
        init=wedge(I)[0]
        z=normalized(chain(o,forms,p,init),p)
        total=defaultdict(Q)
        for (k,c),v in z.items(): total[k]+=v
        total=r.clean(total)
        if total:
            print("C source",I,"output",[(items(k),v) for k,v in total.items()],flush=True)
    if '--all' in sys.argv:
        for I in ((0,1,2),(0,2,4)):
            print("integrated CS degree and values",I,integral(permutations(o),wedge(I)[0]),flush=True)


if __name__=='__main__':
    main()
