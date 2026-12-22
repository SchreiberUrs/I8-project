"""Rigid two-form-charge map from pure to singly fermionic bottom five-wave inputs."""
from collections import Counter,defaultdict,deque
from itertools import combinations,permutations,product
from math import gcd
from functools import reduce

legs=tuple(range(5))
bases=tuple(product(*[tuple(i for i in legs if i!=j) for j in legs]))
pairs=tuple(combinations(legs,2))


def sign_to_ferm(i,a,pair):
    T=tuple(j for j in legs if j not in (i,a))
    if not set(pair)<=set(T): return None
    w=(set(T)-set(pair)).pop()
    # gamma(iota_v A) acting on e_u wedge e_v; left-right order gives a common sign.
    sign=(-1)**T.index(w)
    return w,sign


def incidence():
    rows=[]
    for A in bases:
        for uv in pairs:
            row={}
            for i in legs:
                z=sign_to_ferm(i,A[i],uv)
                if z is None: continue
                w,c=z
                col=(i,A[:i]+(w,)+A[i+1:])
                row[col]=c
            if row: rows.append(row)
    return rows


def primitive(z):
    g=reduce(gcd,z.values(),0)
    if g:
        if z[min(z)]<0: g=-g
        if g!=1: z={i:v//g for i,v in z.items()}
    return z


def ranks(rs):
    adjacency=defaultdict(list)
    for i,row in enumerate(rs):
        for c in row: adjacency[c].append(i)
    left=set(adjacency)
    hist=Counter()
    certificates=[]
    while left:
        start=min(left); seen=set(); nodes={start}; todo=[start]
        while todo:
            for k in adjacency[todo.pop()]:
                if k in seen: continue
                seen.add(k)
                for c in rs[k]:
                    if c not in nodes: nodes.add(c); todo.append(c)
        left-=nodes
        piv={}
        for k in sorted(seen,key=lambda k:(len(rs[k]),k)):
            row=rs[k].copy()
            while row:
                j=min(row)
                if j not in piv:
                    piv[j]=primitive(row)
                    break
                p=piv[j]; a,b=p[j],row[j]
                indices=row.keys()|p.keys()
                row=primitive({i:z for i in indices if (z:=a*row.get(i,0)-b*p.get(i,0))})
        hist[len(nodes),len(seen),len(piv)]+=1
        if len(piv)<len(nodes):
            certificates.append((nodes,piv))
    return hist,certificates


def orbits(marked):
    group=[g for g in permutations(legs) if not marked or g[4]==4]
    todo=set(bases)
    hist=Counter()
    while todo:
        a=min(todo)
        S={tuple(g[a[g.index(i)]] for i in legs) for g in group}
        todo-=S
        hist[len(S)]+=1
    return hist


def main():
    rows=incidence()
    hist,cert=ranks(rows)
    n=sum(k[0]*v for k,v in hist.items())
    rank=sum(k[2]*v for k,v in hist.items())
    assert n==5*4**5
    print("orbits",orbits(False),orbits(True))
    print("columns, nonempty rows, exact rank, kernel",n,len(rows),rank,n-rank)
    print("component histogram (columns, equations, rank):",hist)
    print("singular components",len(cert))


if __name__=='__main__':
    main()
