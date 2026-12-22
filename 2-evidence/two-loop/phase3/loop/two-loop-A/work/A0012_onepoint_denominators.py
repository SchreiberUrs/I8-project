"""Count actual fixed-momentum B10 denominator products through the first
two nonvanishing edge counts. Burnside for the two equal neutral label pairs.
"""
from A0012_ordinary_routes import endpoint,transition,step,kinds
from A0012_onepoint_upper import chart,add
from itertools import product,combinations
from collections import defaultdict
from pathlib import Path
from math import factorial,comb
import json
def fixed_pair(h):
    target=(8-h,h,1);items=((0,1,0),(1,0,0),(0,2,0));bare=endpoint((0,0,0))
    D={(0,0,0):{bare:1}}
    for axis in range(3):
        for k in sorted(product(*(range(n+1) for n in target)),key=sum):
            bag=D.get(k,{})
            for j,v in enumerate(items):
                if k[j]==target[j]:continue
                t=list(k);t[j]+=1;t=tuple(t);out=D.setdefault(t,{});op=transition(v,axis)
                for x,n in bag.items():
                    z=step(x,op)
                    if z:out[z]=out.get(z,0)+n*t[j]
    ans=[0]*4
    for x,n in D[target].items():
        for i,ok in enumerate(kinds(x&bare)):ans[i]+=n*int(ok)
    return ans
def main():
    P=chart()[2];r=Path(__file__).parent;z=json.loads((r/'A0012-ordinary-routes.json').read_bytes())['routes'];out={}
    for h in (0,1):
        k=f'{h},{10-h},0';tmp={}
        for e,*v in z[k]:
            if e<12:continue
            f=fixed_pair(h) if e==12 else [0]*4
            assert all((a+2*b)%4==0 for a,b in zip(v,f))
            tmp[e]=dict(generic=v,fixed_by_one_individual_twin_swap=f,actual=[(a+2*b)//4 for a,b in zip(v,f)])
        out[k]=tmp
    # Positive height orders each neutral-only section. Holomorphic charged
    # coordinate is 0 before both, +/-1 between and zero again after both;
    # the outside sections have positive and negative neutral height respectively.
    ht=(10,1,2,4);assert all(sum(p[i]*ht[i] for i in range(4))>0 for p in P[:8])
    assert all(add(P[i],P[j]) not in P and any(add(P[i],P[j])) for i,j in combinations(range(10),2))
    assert [[i,j] for i,j in combinations(range(10),2) if P[i]==P[j]]==[[0,1],[2,3]]
    print(json.dumps(dict(data=out,ordered_columns=['physical','FP path0 physical','FP any','union'],height=ht,chart='actual screened 10C / 9C1H; denominator only, preceding any numerator weight cancellation'),indent=2))
if __name__=='__main__':main()

