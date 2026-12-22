"""Order census from universal creation operators on each side of the charged hard leg."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations,permutations
import hard_phase as hp
hc=hp.hc


def rank(vs):
    rows={}
    for v in vs:
        z=list(map(Q,v))
        for j,row in rows.items():
            y=z[j]
            if y: z=[x-y*a for x,a in zip(z,row)]
        i=next((j for j,x in enumerate(z) if x),None)
        if i is not None:
            c=z[i]; rows[i]=[a/c for a in z]
    return len(rows)


@lru_cache(maxsize=None)
def allowed(L,R,odd):
    h=hc.geom()
    zero=(0,)*4
    v=[h[i][:4]+zero for i in L]+[zero+h[i][:4] for i in R]
    if odd:
        v += [tuple(int(j==i)-int(j==i+4) for j in range(8)) for i in (1,2,3)]
    return rank(v)==len(v)


def count(ids,odd):
    results=Counter()
    for o in permutations(ids+(8,)):
        at=o.index(8)
        if allowed(tuple(sorted(o[:at])),tuple(sorted(o[at+1:])),odd):
            results[at]+=1
    return results


if __name__=="__main__":
    b=Counter(); z=Counter(); total=0; surviving=0
    for ids in combinations(range(8),4):
        comp=tuple(i for i in range(8) if i not in ids)
        a=sum(count(ids,False).values()); c=sum(count(comp,True).values())
        b[a]+=1; z[c]+=1
        total+=a*c; surviving+=bool(a*c)
    print("form-line order-count histogram",dict(sorted(b.items())))
    print("gravitino-line order-count histogram",dict(sorted(z.items())))
    print("paired surviving labelled orderings",total,"of",70*120**2,"nonempty partitions",surviving)

