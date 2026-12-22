"""Target weight-space capacities for priced normal histograms in the rank-three linear Ward test."""
from ward_three_graviton_orbits import *
from itertools import product
from collections import Counter
from math import factorial,prod

@lru_cache(None)
def strips(shape,r):
    end=shape[1:]+(0,)
    return [tuple(v for v in x if v) for x in product(*(range(a,b+1) for a,b in zip(end,shape))) if sum(shape)-sum(x)==r]

@lru_cache(None)
def kostka(shape,weights):
    if not weights:return int(not shape)
    if len(shape)>len(weights):return 0
    if not shape:return int(sum(weights)==0)
    return sum(kostka(mu,weights[:-1]) for mu in strips(shape,weights[-1]))

def capacity(shape,hist):
    comp=tuple(8-x for x in reversed(shape))
    lifted=tuple(x for x in (8,)+comp if x)
    return factorial(7)//prod(factorial(k) for k in Counter(hist).values())*kostka(lifted,tuple(sorted(x for x in hist if x)))

def offers(w,rank,files):
    a=[]
    for s in files:
        f=ROOT/f'simplex-histogram-price-{s}.json'
        data=json.loads(f.read_bytes())
        a.extend((x[3],tuple(x[2])) for x in data['rows'] if x[:2]==[w,rank])
    return sorted(a)

def floor(w,rank,files):
    seq=offers(w,rank,files);D=20-2*w
    ss=[tuple(reversed(x)) for x in combinations_with_replacement(range(9),5) if sum(x)==D]
    lows=[]
    for i,sh in enumerate(ss):
        amt=0
        for j,(price,hist) in enumerate(seq):
            amt+=capacity(sh,hist)
            if amt>=dimension(sh):break
        else:raise ValueError(('incomplete',sh))
        lows.append([j,price,sh])
    return sorted(lows,reverse=True)

if __name__=='__main__':
    fs=sys.argv[1].split(',')
    for w in (2,4,6,8,10):
        print(w,floor(w,6,fs)[:3])

