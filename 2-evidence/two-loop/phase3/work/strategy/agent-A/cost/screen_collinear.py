"""Three-plus-six collinear Ward witness. Price floors on complete soft histograms.

No quantum value is used. A capacity floor is a necessary condition for the
histogram witness, never an attained price. All paths are relative to this file.
"""
from collections import defaultdict,Counter
from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement,product
from math import factorial,prod
from pathlib import Path
import json,sys,time

BASE=Path(__file__).resolve().parents[3] / "theorist-ultra"
def read(name):
    return json.loads((BASE/name).read_bytes())

@cache
def strips(shape,degree):
    if not shape:
        return [()] if degree==0 else []
    lows=shape[1:]+(0,)
    return [tuple(x for x in row if x) for row in product(*(range(lo,hi+1) for lo,hi in zip(lows,shape)))
            if sum(shape)-sum(row)==degree]

@cache
def kostka(shape,weights):
    if not weights: return int(not shape)
    if len(shape)>len(weights): return 0
    return sum(kostka(nu,weights[:-1]) for nu in strips(shape,weights[-1]))

@cache
def dim4(shape):
    return int(prod(Fraction(shape[i]-shape[j]+j-i,j-i) for i in range(4) for j in range(i+1,4)))

@cache
def capacity(shape,hist):
    mult=factorial(6)//prod(factorial(k) for k in Counter(hist).values())
    return mult*kostka(tuple(x for x in (8,)+shape if x),tuple(x for x in hist if x))

def prices():
    rates={}
    for w,hist,charges,byrank,*_ in read("simplex-global-profile-price-02468.json")["rows"]:
        species="".join(s*n for s,n in zip("HCS",map(int,hist.split(","))))
        rates[tuple(sorted(zip(species,charges)))]=byrank
    images=read("ward-triplet-image-65521.json")
    by=defaultdict(list)
    for profile,m,wins in images["rows"]:
        for ir in wins: by[m,ir].append(tuple(map(tuple,profile)))
    types=sorted({leg for entry in rates for leg in entry})
    out={}
    for soft in combinations_with_replacement(types,6):
        hist=tuple(sorted(4-q for s,q in soft))
        charge=sum(q for s,q in soft)
        for w in (2,4,6,8,10):
            m=4+2*w+charge
            if not 0<=m<=8:continue
            for effective,ir in by:
                if effective!=m:continue
                key=w,m,ir,hist
                choices=[rates[tuple(sorted(soft+ht))] for ht in by[m,ir]]
                best=list(map(min,zip(*choices)))
                if key not in out:out[key]=best
                else:out[key]=list(map(max,zip(out[key],best)))
    return out

def rank_floors(allprices):
    groups=defaultdict(list)
    for (w,m,ir,hist),rates in allprices.items():
        for rank,cost in enumerate(rates,3):
            groups[w,m,ir,rank].append((cost,hist))
    extrema=defaultdict(list)
    for (w,m,ir,rank),offers in groups.items():
        n=20+2*w-m
        if not 0<=n<=32:continue
        shapes=[tuple(reversed(sh)) for sh in combinations_with_replacement(range(9),4) if sum(sh)==n]
        offers.sort()
        best_cost=0.
        for sh in shapes:
            needed=dim4(sh)
            for i,(c,h) in enumerate(offers):
                needed-=capacity(sh,h)
                if needed<=0:break
            else:raise ValueError(("incomplete",w,m,ir,sh))
            if c>=best_cost:best_cost=c;witness=(sh,h)
        extrema[w,rank].append((best_cost,m,ir,witness))
    return {k:max(items) for k,items in extrema.items()}

def fixed_pair_screen():
    data=read("simplex-global-profile-price-02468.json")
    rates={}
    for w,hist,charges,byrank,*_ in data["rows"]:
        species="".join(s*n for s,n in zip("HCS",map(int,hist.split(","))))
        rates[tuple(sorted(zip(species,charges)))]=byrank
    im=read("ward-triplet-image-65521.json")
    pieces={m:[t for t,s,n in ir] for m,ir in im["physical_fibre"]}
    by=defaultdict(list)
    for profile,m,wins in im["rows"]:
        for t in wins:by[m,t].append(tuple(map(tuple,profile)))
    T=sorted({i for k in rates for i in k})
    pair_options=[(("H",-4),("H",4)),(("C",-2),("C",2)),(("S",-3),("S",3))]
    key=lambda seq:tuple(sorted(seq))
    cwr=combinations_with_replacement
    caps={}
    for w in (2,4,6,8,10):
        offer=[0.]*5
        lim=[None]*5
        for m in range(9):
            softs=[soft for soft in cwr(T,4) if sum(z for t,z in soft)+4-m==-2*w]
            if not softs: continue
            for t in pieces[m]:
                for j in range(5):
                    alts=[]
                    for hp in pair_options:
                        opts=[min((rates[key(soft+hp+ht)][j],ht) for ht in by[m,t]) for soft in softs]
                        cost,ht=max(opts)
                        alts.append((cost,t,hp,softs[opts.index((cost,ht))],ht))
                    cost,*arg=min(alts)
                    if cost>offer[j]:
                        offer[j]=cost;lim[j]=[m,*arg]
        caps[w]=offer
        print(w,[round(c/1e9,4) for c in offer],lim[0],lim[3])

if __name__=="__main__":
    fixed_pair_screen()
    start=time.process_time()
    pr=prices()
    floor=rank_floors(pr)
    for w in (2,4,6,8,10):
        for rank in (3,4,5,6):
            print(w,rank,floor[w,rank])
    print("CPU seconds",round(time.process_time()-start,3))
