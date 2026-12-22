"""Exact spherical Spin(7) multiplicities of the four-plane Gram jet types."""
from collections import Counter
from functools import lru_cache
from itertools import product,combinations,permutations
from pathlib import Path
import json
ROOT=Path(str(__import__('pathlib').Path(__file__).resolve().parents[3]/'vendor/Codex/2026-11-08/continue-the-i8-deformation-proof-project/work'))
def sg(p):
    return (-1)**sum(i>j for k,i in enumerate(p) for j in p[k+1:])
@lru_cache(None)
def exterior(k):
    v=Counter()
    for cs in combinations(tuple(product((-1,1),repeat=3)),k):
        v[tuple(map(sum,zip(*cs))) if cs else (0,0,0)]+=1
    return v
def mult(a,b,target):
    if min(a,b)<0 or max(a,b)>8:return 0
    return sum(v*exterior(b)[tuple(t-x for t,x in zip(target,k))] for k,v in exterior(a).items())
def spherical(a,b,l):
    rho=(5,3,1)
    t=(2*l+5,3,1)
    total=0
    for p in permutations(range(3)):
        for signs in product((-1,1),repeat=3):
            w=tuple(t[i]-signs[i]*rho[p[i]] for i in range(3))
            det=sg(p)*signs[0]*signs[1]*signs[2]
            total+=det*(mult(a,b,w)-mult(a+1,b-1,w))
    return total
def main():
    flags=json.loads((ROOT/"five-jet-flag-bounds.json").read_bytes())
    for item in flags:
        j=item["j"]
        total=0
        for row in item["types"]:
            a,b,h=(row[k] for k in ("a","b","dimension"))
            f=[spherical(a,b,l) for l in range(5)]
            n=sum(f[l] for l in range(j+1,5) if (l-j)%2==0)
            print(j,(a,b),h,f,"bad",h*n,flush=True)
            total+=h*n
        print("total",j,total,flush=True)
if __name__=="__main__":main()
