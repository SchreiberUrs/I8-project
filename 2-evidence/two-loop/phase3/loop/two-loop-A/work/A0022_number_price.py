"""Entire stationary chart costs at fixed external fermion number, without a fixed hard polarization quartet."""
from collections import Counter
from functools import cache
from itertools import combinations_with_replacement,product
from pathlib import Path
from subprocess import run
from time import perf_counter
import json,sys
from A0013_angular_transfer import controls
from A0022_flow import batch
from A0022_all_normal import canonical,merges
from A0022_chart_prices import params,lookup,D
from B19_torus_trees import code
ROOT=Path(__file__).resolve().parent
@cache
def sets(k,n):return list(combinations_with_replacement({'H':(-4,-2,0,2,4),'C':(-2,0,2),'S':(-3,-1,1,3)}[k],n))
def profiles(n,f):
    for h in range(n-f+1):
        c=n-f-h;w='H'*h+'C'*c+'S'*f;k=f'{h},{c},{f}'
        for a,b,v in product(sets('H',h),sets('C',c),sets('S',f)):
            q=a+b+v;wt=-sum(q)//2
            if wt in (2,4,6,8,10):yield wt,k,w,q
def main():
    controls();st=perf_counter();mode=sys.argv[1]
    ar=D('fixed-parity')['arities'];jobs=[]
    for n in range(4,10):
        valid=sorted(map(int,ar[str(n)]['fixed_particle_patterns']))
        fs=[max(valid)] if mode=='extreme' else ([2] if mode=='two' else [min(valid)] if mode=='minimum' else sorted({max(2,max(valid)-2)}))
        for f in fs:jobs.extend(profiles(n,f))
    bare={**lookup('marginal')};compiled={**lookup('compiled')}
    for tab,stage in ((bare,'ward'),(compiled,'dressed')):
        keys=sorted({(k,q) for w,k,n,q in jobs if (k,q) not in tab})
        for lo in range(0,len(keys),120):
            controls();p=keys[lo:lo+120];tab.update(zip(p,batch([(k,[q],stage,True,0) for k,q in p]),strict=True))
    offers={};cover=Counter();total=0
    coupons=lookup('coupons');fitted=lookup('fitted');par=[params(r) for r in range(3,8)]
    for lo in range(0,len(jobs),500):
        controls();g=jobs[lo:lo+500]
        def args(word,qs):
            axes=','.join(str(code((q,))) for q in qs)
            hard=','.join(str(code((q,0,0))) for q in qs[:4])
            return word+' 1 '+axes+' '+hard+'\n'
        process=run([str(ROOT/'A0022FermionTrees.exe')],input=''.join(args(n,q) for w,k,n,q in g),text=True,capture_output=True,check=True,cwd=ROOT.parent)
        for (w,k,word,q),line in zip(g,process.stdout.splitlines(),strict=True):
            n=len(word);f=word.count('S');cs={}
            for token in line.split():
                j,v=map(int,token.split('='));cs[f'{j//100},{j//10%10},{j%10}']=v
            assert cs[k]==1;total+=sum(cs.values());cover[n,f,w]+=1
            good=[(kk,v) for i,j,s,kk,v in merges(word,q) if (kk,v) in coupons] if n>=7 else []
            for r,(keys,unit,rate) in enumerate(par,3):
                rt=dict(zip(keys,rate));col={k0:v*rt[k0] for k0,v in cs.items()};col[k]=min(rt[k],unit(k,bare[k,q]))
                for kk,v in good:col[kk]-=max(0.,rt[kk]-unit(kk,coupons[kk,v]))
                assert min(col.values())>-.001
                cp=unit(k,compiled[k,q]);direct=sum(col.values());fit=sum(v for t,v in col.items() if not t in fitted)
                for tag,p in [('angular_only',fit),('direct_only',direct),('angular',min(cp,fit)),('direct',min(cp,direct)),
                        ('setup',min(fit,cp+10**7)),('inflated',min(fit,1.5*cp+10**7)),('double_rate',min(fit,2*cp+10**7))]:
                    key=n,f,w,r,tag
                    if key not in offers or offers[key][0]<p:offers[key]=[p,k,q,compiled[k,q],bare[k,q],cp,fit,direct]
    print(json.dumps(dict(mode=mode,patterns=len(jobs),stationary_placements=total,counts=[[list(k),v] for k,v in sorted(cover.items())],
        offers=[[list(k),v] for k,v in sorted(offers.items())],all_orbits=[[w,k,q,bare[k,q],compiled[k,q]] for w,k,n,q in jobs],
        seconds=perf_counter()-st),separators=(',',':')))
if __name__=='__main__':main()
