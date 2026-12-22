"""Count the screened upper FP words dropping null-flux runs of three.
Retain a pair counter and average the exact signed matching test over the
labelled neutral legs. Path endpoints can only give additional exclusions.
"""
from collections import Counter,defaultdict
from itertools import product
from fractions import Fraction
from pathlib import Path
from time import perf_counter
import json
from A0012_top_boost_routes import DATS,SM,endpoint,mapping,apply,coeff,add,contains
from A0013_angular_transfer import controls

ROOT=Path(__file__).resolve().parent
NEUTRAL=(1,0,0)

def count(tag,E):
    budget=13-E
    slack=2*(E-12)
    space=('HCS','vw','vw')
    h=defaultdict(Counter)
    for d in DATS:
        if sum(d)>budget:continue
        for fields in product(*space):
            mask=endpoint(fields,d,tag,slack,False)
            if mask:h[d,sum(d)][fields,mask,0,0]=1
    for ax in range(3):
        controls()
        for d in sorted(product(*(range(n+1) for n in SM)),key=sum):
            for used in range(budget+1):
                for u in DATS:
                    n=sum(u);dd=add(d,u)
                    if not n or used+n-1>budget or not contains(dd):continue
                    dest=h[dd,used+n-1];mul=coeff(d,u)
                    for (fields,mask,run,pairs),v in h[d,used].items():
                        for b in space[ax]:
                            raw=(run+1) if u==NEUTRAL and fields[ax]==b=='w' else 0
                            if raw>=3:continue
                            m=apply(mask,mapping(fields[ax],b,ax,u,tag,slack))
                            if m:
                                key=(fields[:ax]+(b,)+fields[ax+1:],m,raw,pairs+int(raw==2))
                                dest[key]+=mul*v
        # End of this path. Its two-point vertices never straddle a theta endpoint.
        reset=defaultdict(Counter)
        for bin_,values in h.items():
            for (fields,mask,_,pairs),v in values.items():reset[bin_][fields,mask,0,pairs]+=v
        h=reset
    out=Counter()
    for (d,used),v in h.items():
        u=tuple(a-b for a,b in zip(SM,d))
        if used+sum(u)!=budget:continue
        for (fields,m,_,pairs),v0 in v.items():
            if m&endpoint(fields,u,tag,slack,True):out[pairs]+=coeff(d,u)*v0
    return out

def main():
    start=perf_counter()
    counts=json.loads((ROOT/'A0012-top-boost-routes.json').read_bytes())['counts']
    groups=json.loads((ROOT/'A0012-cancelled-top-words.json').read_bytes())['census']
    refs=json.loads((ROOT/'A0013-neutral-fp.json').read_bytes())
    results={}
    for tag,E in product('CH',(12,13)):
        ps=count(tag,E);old=counts[f'{tag},{E},FP'][0]*6
        removed=groups[f'{tag},{E}']['FP_all_roles'];ps[0]=6*ps[0]-removed
        for p in list(ps):
            if p:ps[p]*=6
        rec={}
        for name in ('raw','twins_averaged_times_four'):
            rd=refs[name];weighted={}
            for p,num in ps.items():
                keep=rd['live'].get(str(p),0);drop=rd['zero'].get(str(p),0)
                x=Fraction(num*keep,keep+drop);assert x.denominator==1
                weighted[p]=int(x)
            rec[name]=dict(after_matching=weighted,total=sum(weighted.values()))
        assert sum(ps.values())<=old-removed
        results[f'{tag},{E}']=dict(before=old-removed,after_triple=dict(ps),
            triple_zero=old-removed-sum(ps.values()),**rec)
    print(json.dumps(dict(results=results,seconds=perf_counter()-start,
        convention='Includes three physical path roles and both FP orientations. Labelled words after completed bare C short bubble. Triple screening stops at path endpoints; signed determinant exclusions use two-vertex singles only.'),indent=2))
if __name__=='__main__':main()
