"""Exact hard S3 times equal-soft-slot characters on minimal longitudinal tensors."""
from itertools import permutations
from math import prod
def cycles(p):
    seen=set();out=[]
    for i in range(len(p)):
        if i in seen:continue
        v=[];j=i
        while j not in seen:seen.add(j);v.append(j);j=p[j]
        out.append(v)
    return out
def traceE(power,ord):
    trace,det=[(2,1),(0,-1),(-1,1)][ord-1 if power%ord else 0]
    return trace,det
def symtrace(a,power,ord):
    t,d=traceE(power,ord);u,v=1,t
    for _ in range(a):u,v=v,t*v-d*u
    return u
def eval0(ks,char):
    grp=[p for p in permutations(range(4)) if tuple(ks[i] for i in p)==ks]
    val=0
    for p in grp:
        for ord,n in [(1,1),(2,3),(3,2)]:
            val+=n*char(p)*prod(symtrace(3-ks[c[0]],len(c),ord) for c in cycles(p))
    assert val%(6*len(grp))==0
    return val//(6*len(grp))
def run(c3):
    k3222=lambda p:(3 if len(cycles(p))==4 else -1 if len(cycles(p))==3 else c3)
    cases=[('2211',(2,2,1,1),lambda p:1 if p[0]==0 else -1),
           ('3111',(3,1,1,1),lambda p:sum(p[i]==i for i in (1,2,3))-1),
           ('3210',(3,2,1,0),lambda p:1),('3300',(3,3,0,0),lambda p:1 if p[2]==2 else -1),
           ('3330',(3,3,3,0),lambda p:1),('3321',(3,3,2,1),lambda p:3 if p[0]==0 else 1),
           ('3222',(3,2,2,2),k3222)]
    vals={s:eval0(k,f) for s,k,f in cases}
    print('three-cycle trace',c3,'minimal combined Bose coefficients',vals,flush=True);return vals
if __name__=='__main__':run(0);run(3)

