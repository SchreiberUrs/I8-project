"""External nine-slot normal-histogram dimensions before choosing a rank-three momentum specialization."""
from ward_histogram_capacity import *
from functools import lru_cache

@lru_cache(None)
def nine_menu(w,r):
    f=ROOT/'simplex-global-profile-price-02468.json';d=json.loads(f.read_bytes());out={}
    for ww,k,q,rates,_,__ in d['rows']:
        if ww==w:
            h=tuple(sorted(4-v for v in q));p=rates[r-3];out[h]=max(out.get(h,0.),p)
    return out

@lru_cache(None)
def cap9(sh,h):
    rep=tuple(v for v in (8,8)+tuple(8-x for x in reversed(sh)) if v)
    return factorial(9)//prod(factorial(k) for k in Counter(h).values())*kostka(rep,tuple(x for x in h if x))
def calc(w,r):
    seq=sorted((p,h) for h,p in nine_menu(w,r).items());reports=[]
    for v in combinations_with_replacement(range(9),5):
        if sum(v)!=20-2*w:continue
        sh=tuple(reversed(v));size=0
        for j,(p,h) in enumerate(seq):
            size+=cap9(sh,h)
            if size>=dimension(sh):break
        reports.append((j,p,sh))
    return max(reports),len(seq)
if __name__=='__main__':
    for r in (3,4,5,6):
        print(r,[(w,calc(w,r)) for w in (2,4,6,8,10)],flush=True)

