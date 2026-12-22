"""Combine independent nonzero Ward minors shape by shape and price their common nine-slot menu."""
from collections import Counter,defaultdict
from itertools import combinations_with_replacement
from hashlib import sha256
from functools import cache
import json
from price_root_profiles import COST,check_stop,read

def checked_menus(menu,vals):
    certificates=defaultdict(list)
    for pat in ("six-orbit-nine-w*-p*.json","cyclic-w*-p*.json"):
        for path in sorted(COST.glob(pat)):
            d=read(path)
            key=d["w"],tuple(tuple(h) for h in d["menu"])
            certificates[key].append((path,d))
    vals_by=defaultdict(list)
    for i,q in enumerate(menu.q):vals_by[tuple(sorted(4+t for t in q))].append(i)
    ready=[]
    for (w,hs),receipts in certificates.items():
        check_stop()
        shapes={tuple(reversed(x)) for x in combinations_with_replacement(range(9),5) if sum(x)==20-2*w}
        got={};files={}
        for p,d in receipts:
            used=False
            for name,z in d["results"].items():
                sh=tuple(map(int,name.split(",")))
                from fractions import Fraction
                from math import prod
                dim=int(prod(Fraction(sh[i]-sh[j]+j-i,j-i) for i in range(5) for j in range(i+1,5)))
                assert dim==z["dimension"] and z["rank"]<=dim
                if z["rank"]==dim and name not in got:
                    got[name]=[dim,p.name];used=True
            if used:files[p.name]=sha256(p.read_bytes()).hexdigest()
        if len(got)!=len(shapes):continue
        assert {tuple(map(int,k.split(","))) for k in got}==shapes
        ids=[]
        for h in hs:
            assert sum(h)==36-2*w and list(h)==sorted(h)
            expected=1
            for d in (2,4,6):expected*=h.count(d)+1
            assert len(vals_by[h])==expected,(h,len(vals_by[h]),expected)
            ids.extend(vals_by[h])
        rates=[max(vals[i][r-3] for i in ids) for r in range(3,8)]
        ready.append(dict(w=w,grades=hs,full_by_shape=got,sources=files,physical_profiles=len(ids),
                          rates=rates,dimension_sum=sum(v[0] for v in got.values())))
    return ready
if __name__=="__main__":
    from refine_portfolio import BothMenus
    m=BothMenus();v,known=m.history();v=m.conservative(v,known)
    records=checked_menus(m,v)
    (COST/"complete-nine-grade-certificates.json").write_text(json.dumps(records,indent=2)+"\n","ascii")
    for z in records:print(z["w"],len(z["grades"]),len(z["full_by_shape"]),z["physical_profiles"],z["rates"],flush=True)
