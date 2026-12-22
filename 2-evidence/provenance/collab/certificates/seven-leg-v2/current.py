"""Evaluate the full reduced order-two balanced current over Q without dependencies.
Use evaluate(momenta, polarizations, vector_slots) in the charge conventions
of Steps 5b-8. Input slots may appear in any order. Vector testers are
transverse, and a form tester supplies its potential modulo its own momentum.
Unit first seed and classical bracket; multiply by k**2/g0 for other scales.
"""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path
import json, sys

HERE=Path(__file__).resolve().parent

def parity(p):
    return (-1)**sum(a>b for i,a in enumerate(p) for b in p[i+1:])

def det(rows):
    a=[list(row) for row in rows]
    scalar=1
    prior=1
    integers=all(isinstance(x,int) for row in a for x in row)
    for j in range(len(a)-1):
        pivot=next((i for i in range(j,len(a)) if a[i][j]),None)
        if pivot is None:return 0
        if pivot!=j:
            a[j],a[pivot]=a[pivot],a[j]
            scalar=-scalar
        for i in range(j+1,len(a)):
            for k in range(j+1,len(a)):
                z=a[i][k]*a[j][j]-a[i][j]*a[j][k]
                if integers:
                    assert z%prior==0
                    a[i][k]=z//prior
                else:a[i][k]=Fraction(z,prior)
        prior=a[j][j]
    return scalar*a[-1][-1]

@lru_cache(None)
def cochain(b):
    return json.loads((HERE/"v2-coefficients.json").read_text(encoding="utf-8"))[str(b)]

def evaluate(momenta,polarizations,vector_slots):
    if len(momenta)!=7 or len(polarizations)!=7:raise ValueError("seven input slots required")
    if any(len(p)!=5 for p in list(momenta)+list(polarizations)):raise ValueError("five components per slot")
    if any(sum(t) for t in zip(*momenta)):raise ValueError("momenta must sum to zero")
    vec=sorted(set(vector_slots))
    if any(i not in range(7) for i in vec):raise ValueError("invalid vector slot")
    form=[i for i in range(7) if i not in vec]
    if any(sum(h*p for h,p in zip(momenta[i],polarizations[i])) for i in vec):
        raise ValueError("vector polarizations must be transverse")
    b=len(form);v=len(vec)
    if b not in (1,3,5,7):return Fraction(0)
    # Reordering across commuting forms has no suspended sign. Preserve vector order.
    h=[momenta[i] for i in vec+form];x=[polarizations[i] for i in vec];a=[polarizations[i] for i in form]
    primal=h+a;n=len(primal);q=cochain(b)
    minor={}
    for combi in combinations(range(n),5):
        z=det([primal[i] for i in combi])
        if z:
            for p in permutations(combi):
                minor[p]=parity(p)*z
    dot=[[sum(u*t for u,t in zip(z,y)) for y in primal] for z in x]
    moves=[(vp+tuple(v+j for j in fp)+tuple(7+j for j in fp),parity(vp))
           for vp in permutations(range(v)) for fp in permutations(range(b))]
    nd=(3+b)//2
    # Evaluate the symmetrized contraction with a marked h^a on each form.
    total=0
    for g,coef in zip(q["graphs"],q["numerator"]):
        if not coef:continue
        groups={u:j for j,group in enumerate(g) for u in group if u<0 or u>=7}
        split=[s for s in range(b) if groups[-1-s]!=groups[7+s]]
        value=0
        for bits in product((0,1),repeat=len(split)):
            flip={s for s,bit in zip(split,bits) if bit}
            def rename(t):
                if t<0:
                    s=-1-t
                    return 7+s if s in flip else v+s
                if t>=7 and t-7 in flip:return v+t-7
                return t
            deltas=[[rename(t) for t in d] for d in g[:nd]]
            slots=[rename(d[0]) for d in g[nd:]]
            part=0
            for perm,sg in moves:
                term=sg
                for five in deltas:
                    term*=minor.get(tuple(perm[j] for j in five),0)
                    if not term:break
                if term:
                    term*=prod(dot[perm[j]][perm[k]] for j,k in enumerate(slots))
                    part+=term
            value+=(-1)**len(flip)*part
        total+=coef*value
    return Fraction(total,q["denominator"])

if __name__=="__main__":
    if len(sys.argv)!=2:raise SystemExit("python current.py input.json (momenta, polarizations, vector_slots)")
    d=json.loads(Path(sys.argv[1]).read_text())
    print(evaluate(d["momenta"],d["polarizations"],d["vector_slots"]))

