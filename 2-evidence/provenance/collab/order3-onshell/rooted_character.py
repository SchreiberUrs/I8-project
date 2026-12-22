"""Exact characteristic-zero counts for one distinguished leg in the H6 complex."""
from collections import Counter
from functools import cache
from itertools import product
from pathlib import Path
import ast
import inspect
import json
import sys

HERE = Path(__file__).resolve().parent
COLLAB = HERE.parent
sys.path.insert(0, str(COLLAB / "audit-order3"))
sys.path.insert(0, str(COLLAB / "order2/replays/order3-separation-independent.zip"))
import geometry_char as g
import h6_euler_audit as cyclic


def line_row():
    # The only change of the cycle index is h_8(C) times C instead of h_9(C).
    source = inspect.getsource(cyclic.line_row)
    old = 'for j in range(excess_max+1):\n            v=sum'
    new = '''rooted = np.zeros_like(coeff[slots])
        for excess in range(excess_max+1):
            rooted[excess] = sum(cycle[1,s]*coeff[slots-1,excess-s]
                                  for s in range(excess+1)) % p
        coeff[slots] = rooted
        for j in range(excess_max+1):
            v=sum'''
    assert source.count(old) == 1
    scope = vars(cyclic).copy()
    exec(compile(source.replace(old,new), "<rooted cycle index>", "exec"),scope)
    return scope["line_row"]()


@cache
def distinguished_hard_before(j,t):
    ans = Counter()
    for degree in range(3,t-3*(j-1)+1):
        for w,n in g.hard_before(j-1,t-degree).items():
            for v in range(-degree,degree+1,2):
                ans[w+v] += n
    return ans


@cache
def distinguished_hard(j,t):
    raw = distinguished_hard_before(j,t).copy()
    raw.update(distinguished_hard_before(j,t-2))
    for w,n in distinguished_hard_before(j,t-1).items():
        raw[w-1] -= n
        raw[w+1] -= n
    return {w:raw[w]-raw[w+2] for w in range(t+1) if raw[w]!=raw[w+2]}


@cache
def distinguished_soft(p,d,k):
    # d matrix factors and k-p mixed rows, one of them marked.
    if not 0<=p<=min(6,k) or d<0:
        return {}
    result=Counter()
    adj=tuple(g.g)
    for marker in ["adj","mixed"]:
        adj_count=d-(marker=="adj")
        mixed_count=k-p-(marker=="mixed")
        if min(adj_count,mixed_count)<0:
            continue
        mats=g.power(adj,adj_count,False)
        rows=g.power(g.rows,mixed_count,False)
        theta=g.power(g.rows,p,True)
        marked=g.rows if marker=="mixed" else tuple((0,x,y) for x,y in adj)
        @cache
        def sl3(x,y):
            return sum(s*mats.get((i-x,j-y),0) for i,j,s in g.weyl)
        chars=Counter()
        for (u,x,y),n in rows.items():
            for (h,i,j),m in theta.items():
                for v,a,b in marked:
                    chars[u+h+v]+=n*m*sl3(x+i+a,y+j+b)
        for w in range(k+1):
            result[w]+=chars[w]-chars[w+2]
    return {w:n for w,n in result.items() if n}


def geometry():
    records=[]
    for ell in range(-16,2):
        for j in range(2,10):
            s=9-j
            t2=13+ell+5*j
            k2=3*(3-ell-j)
            if t2%2 or k2%2 or t2<6*j or not 0<=k2<=2*(s+6):
                continue
            t,k=t2//2,k2//2
            for mark in ("hard","soft"):
                if mark=="soft" and s==0:
                    continue
                h = distinguished_hard(j,t) if mark=="hard" else g.hard(j,t)
                dims=[]
                for p in range(7):
                    f = (g.soft if mark=="hard" else distinguished_soft)(p,s-k+p,k)
                    dims.append(sum(n*f.get(w,0) for w,n in h.items()))
                if any(dims):
                    records.append(dict(ell=ell,j=j,k=k,t=t,mark=mark,hard=h,dims=dims))
    return records


if __name__=="__main__":
    row,primes,classes=line_row()
    rec=geometry()
    totals=Counter()
    for r in rec:
        for p,v in enumerate(r["dims"]):
            if v: totals[r["ell"]+p]+=v
    line=sum((-1)**i*n for i,n in enumerate(row))
    raw=sum((-1 if i%2 else 1)*n for i,n in totals.items() if i<=0)
    data=dict(line=row,primes=primes,torus_classes=classes,line_signed=line,terms=rec,totals=totals,raw_ceiling=line+raw)
    print("line",row,line,"geometric",sorted(totals.items()),"raw ceiling",line+raw)
    (HERE/"rooted-character.json").write_text(json.dumps(data,indent=2),encoding="utf-8")

