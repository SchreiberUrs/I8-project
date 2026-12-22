"""Five bottom three-form waves on the strict 11D Rarita-Schwinger line."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
from itertools import permutations
from pathlib import Path
import sys
import crossed_corner as prior
import strict_cut as cut

HERE=Path(__file__).resolve().parent
INPUTS={"crossed_corner.py":"eea0a2924afc18a7a2e7d24f7dabe609c7613bcfb3ef97ba94af9afd3492252c",
        "strict_cut.py":"d6989aa3e5f9b3520f95cdc95feb04b430a49da669ed5552e0fcd70ee0429302"}
normal=10
dual=prior.dual


def clean(entries):
    return {k:v for k,v in entries.items() if v}


@lru_cache(maxsize=None)
def blade(axes,mask):
    # Unit exterior Clifford product. Each distinct Witt mode acts independently.
    if len(axes)!=len(set(axes)):
        return ()
    def key(i):
        return 2*(i%5)+int(i>=5) if i<10 else 10
    sign=(-1)**sum(key(i)>key(j) for a,i in enumerate(axes) for j in axes[a+1:])
    if normal in axes:
        sign*=(-1)**mask.bit_count()
    for i in reversed(range(5)):
        e,f=i in axes,(i+5) in axes
        occupied=bool(mask & (1<<i))
        if e and f:
            sign*=1 if occupied else -1
        elif e or f:
            if occupied!=f:
                return ()
            sign*=(-1)**((mask% (1<<i)).bit_count())*(2 if f else 1)
            mask^=1<<i
    return ((mask,sign),)


def lift_gamma(axis,state):
    v,m=divmod(state,32)
    return tuple((32*v+n,c) for n,c in blade((axis,),m))


@lru_cache(maxsize=None)
def retract(state):
    # 9 A^{-1}=9 I - gamma^mu gamma_nu on contravariant vector-spinor components.
    v,m=divmod(state,32)
    out=defaultdict(int,{state:9})
    for n,a in blade((v,),m):
        for w in range(11):
            for k,b in blade((dual(w),),n):
                out[32*w+k]-=a*b
    return tuple(clean(out).items())


def add_columns(out,src,col,co=1):
    for j,v in src.items():
        for k,a in col(j):
            out[k]+=co*v*a


@lru_cache(maxsize=None)
def prop(axis,state):
    out=defaultdict(int)
    for j,c in retract(state):
        for k,b in lift_gamma(axis,j):
            for l,a in retract(k):
                out[l]+=c*b*a
    return tuple(clean(out).items())


def contraction(i,axes):
    return [((-1)**j,axes[:j]+axes[j+1:]) for j,h in enumerate(axes) if dual(i)==h]


@lru_cache(maxsize=None)
def vertex(form,state):
    v,m=divmod(state,32)
    out=defaultdict(int)
    for w in range(11):
        t=dual(w)
        for n,c in blade((t,)+form+(v,),m):
            out[32*w+n]+=c
        for a,three in contraction(t,form):
            for b,two in contraction(v,three):
                for n,c in blade(two,m):
                    out[32*w+n]+=a*b*c
    return tuple(clean(out).items())


def operate(src,col):
    out=defaultdict(int)
    add_columns(out,src,col)
    return clean(out)


def apply_prop(src,node):
    out=defaultdict(int)
    for state,v in src.items():
        for i,h in enumerate(node):
            if h:
                for k,a in prop(i,state):
                    out[k]+=v*h*a
    return clean(out)


def chain(order,forms,point,initial):
    # Return numerator with one N and five integer tangential slashes.
    nodes=cut.routed(order,point)
    value={initial:1}
    deriv={}
    for pos in range(5,-1,-1):
        out=defaultdict(int,apply_prop(deriv,nodes[pos]))
        for j,v in value.items():
            for k,a in prop(normal,j):
                out[k]+=v*a
        deriv=clean(out)
        if pos:
            value=apply_prop(value,nodes[pos])
            f=forms[order[pos-1]]
            value=operate(value,lambda j:vertex(f,j))
            deriv=operate(deriv,lambda j:vertex(f,j))
    return deriv


def forms_for(omitted):
    return tuple((i,)+tuple(5+j for j in range(5) if j not in (i,omitted[i]))
                 for i in range(5))


def crosscheck(forms):
    for f in forms:
        for v in range(11):
            for w in range(11):
                indices=(dual(w),)+f+(v,)
                for m in (0,1,7,31):
                    assert dict(blade(indices,m))==dict(prior.single(indices,m))
    for v,m in ((2,31),(10,15),(6,3)):
        # Prior Pauli expression tests the six-gamma/two-gamma relative sign.
        spin=[{} for _ in range(11)]
        spin[dual(v)]={m:1}
        for f in forms:
            z=dict(vertex(f,32*v+m))
            for w in range(11):
                p,q=prior.pauli(dual(w),f,spin)
                a=prior.src.add((1,p),(1,q))
                assert a=={j:24*c for k,c in z.items() for w1,j in [divmod(k,32)] if w1==w}
    for state in range(352):
        source={state:1}
        u=operate(source,retract)
        uu=operate(u,retract)
        # (9I-G)^2=81I-7G, G^2=11G.
        answer=defaultdict(int,{state:18})
        for k,c in u.items():
            answer[k]+=7*c
        assert uu==clean(answer)


def integrate(forms,initial,orders):
    rule=cut.quadrature()
    total=defaultdict(Q)
    for order in orders:
        current=defaultdict(Q)
        for point,w in rule:
            z=chain(order,forms,point,initial)
            factor=w/(sum(point)**5*81**6)
            for k,v in z.items():
                current[k]+=factor*v
        for k,v in current.items():
            total[k]+=v
    return clean(total)


def main():
    for name,h in INPUTS.items():
        assert sha256((HERE/name).read_bytes()).hexdigest()==h
    forms=forms_for((1,2,3,4,0))
    crosscheck(forms)
    if '--survey' in sys.argv:
        for initial in (31,63,159,15,7,10*32+31,5*32+31):
            z=chain(tuple(range(5)),forms,(1,2,3,4,5,6),initial)
            print("point",initial,{k:Q(v,21**5*81**6) for k,v in z.items()})
        return
    initial=int(sys.argv[1]) if len(sys.argv)>1 else 31
    orders=list(permutations(range(5))) if '--all' in sys.argv else [tuple(range(5))]
    print("integrated",initial,len(orders),integrate(forms,initial,orders))


if __name__=="__main__":
    main()
