"""Independent 11D charge audit using signed ordered tuples and direct antisymmetrization.

Integer entries represent 12 times the component supersymmetry map. Upper tensor
indices use the Witt order e1..e5, f1..f5, e0. Jumps between even and odd states
are computed by columns; no Gate A2 code, table of contributions, or state cache is imported.
"""
from collections import Counter
from functools import lru_cache
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import factorial,prod

FULL=tuple(range(5))
AXES=tuple(range(11))
def sign(word):
    return (-1)**sum(x>y for i,x in enumerate(word) for y in word[i+1:])
def dual(i):
    return (i+5)%10 if i<10 else 10
def gamma(i,state):
    if i==10:
        return state,(-1)**len(state)
    j=i%5
    coef=(-1)**sum(x<j for x in state)
    if i<5:
        return (tuple(x for x in state if x!=j),2*coef) if j in state else ((),0)
    return (tuple(sorted(state+(j,))),coef) if j not in state else ((),0)

@lru_cache(None)
def blade(axes,spin):
    if len(set(axes))!=len(axes):
        return (),0
    target=None
    total=0
    for perm in permutations(range(len(axes))):
        cur=spin
        coef=sign(perm)
        for i in reversed(perm):
            cur,f=gamma(axes[i],cur)
            coef*=f
            if not coef:
                break
        if coef:
            if target is not None:
                assert cur==target
            target=cur
            total+=coef
    norm=factorial(len(axes))
    assert total%norm==0
    return target or (),total//norm

def bil(left,right):
    if tuple(sorted(left+right))!=FULL:
        return 0
    return (-1)**(len(left)*(len(left)+1)//2)*sign(left+right)

def eps(*contract):
    s=FULL
    coeff=1
    for i in contract:
        coeff*=(-1)**s.index(i)
        s=tuple(x for x in s if x!=i)
    return s,coeff

@lru_cache(None)
def transition(momentum,param,key):
    """One column, scaled by 12, in ordinary symmetric/alternating components."""
    spin,orientation=param
    out=Counter()
    if key[0]=="h":
        i,j=key[1:]
        rows=((i,j),(j,i)) if i!=j else ((i,j),)
        for a,b in rows:
            for p,v in momentum:
                target,w=blade((b,p),spin)
                out["psi",a,target]+=3*v*w
    elif key[0]=="C":
        for p,v in momentum:
            indices=(p,)+key[1:]
            if len(set(indices))!=4:
                continue
            flux=tuple(sorted(indices))
            coef=v*sign(indices)
            # 12 delta psi^a = Gamma(eta^a wedge F) eps - 2 Gamma(i^a F) eps.
            for a in AXES:
                target,w=blade((dual(a),)+flux,spin)
                out["psi",a,target]+=coef*w
                if a in flux:
                    pos=flux.index(a)
                    target,w=blade(flux[:pos]+flux[pos+1:],spin)
                    out["psi",a,target]-=2*coef*(-1)**pos*w
    else:
        _,i,s=key
        for j in AXES:
            target,w=gamma(dual(j),s)
            out[("h",)+tuple(sorted((i,j)))]+=3*(1+int(i==j))*w*bil(spin,target)
        for a,b in combinations((j for j in AXES if j!=i),2):
            target,w=blade((dual(a),dual(b)),s)
            out[("C",)+tuple(sorted((a,b,i)))]-=3*sign((a,b,i))*w*bil(spin,target)
    return tuple((k,orientation*v) for k,v in out.items() if v)

def step(p,param,state):
    out=Counter()
    for key,coef in state.items():
        for target,v in transition(p,param,key):
            out[target]+=coef*v
    return {k:v for k,v in out.items() if v}

def pair(key,state):
    if key[0]=="h":
        _,i,j=key
        return Q(state.get(("h",)+tuple(sorted((dual(i),dual(j)))),0),2)
    axes=tuple(dual(i) for i in key[1:])
    return sign(axes)*state.get(("C",)+tuple(sorted(axes)),0)

def all_subsets(n):
    for count in range(n+1):
        yield from combinations(range(n),count)

NEG=[eps()]+[eps(i) for i in range(5)]
ZERO=[eps(4,i) for i in range(4)]
PARAM=NEG+ZERO

def leg_polynomial(p,vacuum,test):
    # Work on all charge subsets; no assumed support or boost-drop pruning.
    cache={():vacuum}
    result={}
    for subset in all_subsets(len(PARAM)):
        if subset:
            cache[subset]=step(p,PARAM[subset[0]],cache[subset[1:]])
        if len(subset)%2==0:
            value=pair(test,cache[subset])
            if value:
                result[subset]=value
    return result

def restore(momenta,vacua,tests):
    pol={():1}
    counts=[]
    for p,v,t in zip(momenta,vacua,tests):
        local=leg_polynomial(p,v,t)
        counts.append(len(local))
        next_pol=Counter()
        for left,x in pol.items():
            for right,y in local.items():
                word=left+right
                if len(set(word))==len(word):
                    next_pol[tuple(sorted(word))]+=x*y*sign(word)
        pol={k:v for k,v in next_pol.items() if v}
    # r^10 for q=rQ; graph tensor is the ordered ten-charge coefficient.
    return Q((-2)**5*pol.get(tuple(range(10)),0),12**10),counts

def vacuum(indices,coef=1):
    return {("C",)+tuple(indices):coef}

def top_check():
    p=((0,1),)
    checks=0
    for i,j in combinations(range(5),2):
        for a in range(1,5):
            got=step(p,eps(i,j),{("psi",a,()):1})
            c={k:Q(-v,3) for k,v in got.items() if 0 not in k[1:]}
            word=(i,j,a)
            expected={("C",)+tuple(sorted(word)):sign(word)} if len(set(word))==3 and 0 not in word else {}
            assert c==expected
            checks+=1
        for w in combinations(range(1,5),3):
            got=step(p,eps(i,j),vacuum(w))
            c={k:Q(v,24) for k,v in got.items() if k[1]!=0}
            alpha=lambda a: sign((0,)+w+(a,)) if set((0,)+w+(a,))==set(FULL) else 0
            expected={("psi",a,()):v for a,v in ((j,alpha(i)),(i,-alpha(j))) if a and v}
            assert c==expected
            checks+=1
    return checks

def edge():
    p=((0,-1),)
    state={("psi",4,()):1}
    other=vacuum((1,2,3),-1)
    for param in reversed([NEG[0]]+NEG[2:]):
        state=step(p,param,state)
        other=step(p,param,other)
    raw=Q(state.get(("C",6,7,8),0),12**5)
    assert other=={("psi",9,(1,2,3,4)):12**5}
    # Complement minus times 2r^6; reverse kinetic slash lift Omega/2.
    even_odd=-2*(-2)**3*raw
    odd_even=-2*(-2)**3*(-Q(1,2))*bil((),FULL)
    assert even_odd==odd_even
    # First-order anticommutator at displacement b=f1, b(h)=1.
    p=((5,1),)
    state=vacuum((1,2,3))
    x=step(p,((),1),step(p,eps(0),state))
    y=step(p,eps(0),step(p,((),1),state))
    total={k:Q(-2*(x.get(k,0)+y.get(k,0)),12**2) for k in set(x)|set(y) if x.get(k,0)+y.get(k,0)}
    assert total=={("C",1,2,3):Q(-1,2)}
    return even_odd,odd_even,total["C",1,2,3]

def reduced_unit(p,vac,test_axes,odd_legs):
    polynomial={():1}
    for leg,(mom,initial,axis) in enumerate(zip(p,vac,test_axes)):
        local={}
        for sub in all_subsets(4):
            k=len(sub)
            if k%2!=int(leg in odd_legs):
                continue
            st=initial
            for a in reversed(sub):
                st=step(mom,ZERO[a],st)
            if leg in odd_legs:
                val=Q(st.get(("psi",axis,()),0)*(-2)**((k-1)//2),2*12**k)
            else:
                val=0
                for key,x in st.items():
                    if key[0]!="C": continue
                    for i,y in mom:
                        indices=(i,)+key[1:]+(axis,)
                        if tuple(sorted(indices))==FULL:
                            val+=x*y*sign(indices)
                val=Q(val*(-2)**(k//2),12**k)
            if val: local[sub]=val
        out=Counter()
        for l,x in polynomial.items():
            for r,y in local.items():
                if not set(l)&set(r):
                    out[tuple(sorted(l+r))]+=x*y*sign(l+r)
        polynomial=out
    return polynomial[tuple(range(4))]

def bridges():
    n=top_check()
    legs=[((i,1),) for i in range(4)]+[tuple((i,-1) for i in range(4))]
    vacs=[vacuum(tuple(j for j in range(4) if j!=i),(-1)**i) for i in range(4)]+[vacuum((1,2,3),-1)]
    tests=[("h",i,i) for i in (6,7,8,5)]+[("C",4,9,10)]
    quintic,qs=restore(legs,vacs,tests)
    p=[((0,1),),((1,1),),((0,-1),(1,-1))]
    v=[vacs[0],vacs[1],vacs[-1]]
    cs,cs_support=restore(p,v,[("C",6,7,8),("C",5,2,3),("C",4,9,10)])
    cubic,hs=restore(p,v,[("h",i,i) for i in (6,2,7)])
    hcc,fs=restore(p,v,[("h",6,6),("C",2,3,4),("C",7,8,9)])
    assert (quintic,cs,cubic,hcc)==(-2,-8,4,8)
    units=[reduced_unit(legs,vacs,[1,2,3,0,4],set(range(4))),reduced_unit(p,v,[2,3,4],set())]
    assert units==[-1,-1]
    return dict(reduced_quintic_cubic=units,top_maps=n,quintic=quintic,cs=cs,einstein=cubic,hcc=hcc,edge=edge(),
                full_subset_support=[qs,cs_support,hs,fs])

if __name__=="__main__":
    print(bridges())
