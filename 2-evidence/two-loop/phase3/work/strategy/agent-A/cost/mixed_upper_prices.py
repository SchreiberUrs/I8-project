"""Evaluate the physical hard-source supports for centered linear mixtures of neutral waves."""
from collections import Counter,defaultdict
from functools import cache
from fractions import Fraction as Q
from math import lcm
from time import process_time
from unittest.mock import patch
import json,sys
import new_center_tariffs as base
from new_center_tariffs import H,C,profile,root_function,hc,pad,wedge,upper_pull,scale,RHO,stress,cs,coordinates,encode
from pool_upper_geometry import COST,ULTRA,read,check_stop,options,pool

class Images:
    def __init__(self,center,hard):
        self.root=root_function(center)
        k0=[tuple(pad(tuple(hc.geom()[i]))) for i in (8,9)]
        self.images={};self.paths={};self.checked=0
        for i,row in enumerate(center['centered_frequencies']):
            h=tuple(pad(tuple(map(Q,row))))
            u,v=[wedge(h,hc.form(h[:5],rep+(0,))) for rep in ((-4,0,2,3),(Q(1,21),0,0,0))]
            l=lcm(*(x.denominator for a in (u,v) for x in a.values()))
            self.images[i]=[{k:int(l*y) for k,y in q.items()} for q in (u,v)]
        for j in range(2):
            for leg in range(2):
                raw=[upper_pull({int(m):Q(v) for m,v in pair[leg].items()},scale(-1,RHO[j])) for pair in hard[j]]
                flux=[wedge(k0[leg],x) for x in raw];den=lcm(*(v.denominator for a in raw+flux for v in a.values()))
                inp=[{k:int(v*den) for k,v in a.items()} for a in raw]
                ff=[{k:int(v*den) for k,v in a.items()} for a in flux]
                self.paths[j,leg]=[encode(coordinates(*inp)),ff]
    @cache
    def at(self,i,x,y):
        A,B=self.images[i];n={k:x*A.get(k,0)+y*B.get(k,0) for k in A.keys()|B.keys()};n={k:v for k,v in n.items() if v}
        assert n
        out={}
        for key,(bare,ff) in self.paths.items():
            h=[stress(f,n) for f in ff];c=[cs(f,n) for f in ff]
            out[key]=([encode(coordinates(*h)),encode(coordinates(*c))],[int(bool(h[z]))+2*int(bool(c[z])) for z in range(2)])
        return out
    def data(self,vecs):
        rd={};ps={}
        for key,(bare,_) in self.paths.items():
            j,l=key;rd[j,l,()]=[[],bare];tags=[defaultdict(lambda:H|C),defaultdict(lambda:H|C)]
            for i,(x,y) in enumerate(vecs):
                coords,bits=self.at(i,x,y)[key];rd[j,l,(2*i,)]=coords
                for z in range(2):tags[z][(2*i,)]=bits[z]
            for a in range(2):ps[j,a,l]=profile(tags[a],self.root,{})
        return rd,ps

def main():
    sys.set_int_max_str_digits(0);st=process_time();check_stop()
    rule=read(COST/'upper-polarization-factors.json');normal=read(COST/'pool-multi-upper-dual-7-24-uniform.json')
    price={(c['origin'],c['center'],tuple(occ)):p for c in normal['centers'] for occ,p in c['individual']}
    centers={'old':read(ULTRA/'rank-three-axis-centers.json')['centers'],'new':read(COST/'extended-color-centers.json')['centers']}
    hard=read(ULTRA/'rank-three-angular-rule.json')['hard_pairs'];get,_=options();groups=defaultdict(list)
    for r in rule['rows']:groups[tuple(r['center'])].append(r)
    results=[];ledger={k:0. for k in ('edge','factored','cheaper_by_group','reference')};checks=0
    for (origin,i),rows in sorted(groups.items()):
        check_stop();center=centers[origin][i];im=Images(center,hard);candidates={}
        def value(legs):
            nonlocal checks
            if legs in candidates:return candidates[legs]
            mixed=sum(bool(x and y) for x,y in legs)
            if not mixed:
                c=tuple(int(bool(y))*n for (x,y),n in zip(legs,(2,2,1,1,1,1)))
                expected=price.get((origin,i,c))
                if expected is not None and checks>=8:candidates[legs]=expected;return expected
            def actual(c,h):return im.data(legs)
            with patch.object(base,'lines_at',actual):
                pr=base.prices(i,center,get,hard,[(0,)*6])[0]
            assert pr['common']==0;ans=pr['graph']
            if not mixed and expected is not None:assert abs(ans-expected)<max(1.,expected)*1e-11;checks+=1
            candidates[legs]=ans;return ans
        for r in rows:
            rep=r['repeated'];init=tuple((int(k==0),int(k==2)) for k in rep)
            old=sum(p for (ori,ic,cc),p in price.items() if (ori,ic)==(origin,i) and cc[:2]==tuple(rep))
            offers={}
            for mode in ('edge','factored'):
                v=[value(init+tuple(tuple(map(int,xy)) for xy in vs)) for sc,vs in r[mode]]
                offers[mode]=sum(v);ledger[mode]+=sum(v)
            best=min([(old,'original')]+[(v,k) for k,v in offers.items()]);ledger['cheaper_by_group']+=best[0];ledger['reference']+=old
            results.append(dict(origin=origin,center=i,repeated=rep,original=old,offers=offers,choice=best[1],best=best[0]))
        print(origin,i,'distinct local factors',len(candidates),'pure controls',checks,'CPU',round(process_time()-st,2),flush=True)
    assert checks>=8 and abs(ledger['reference']-normal['numerator'])<3
    full={k:v+normal['common'] for k,v in ledger.items()}
    check_stop();(COST/'mixed-upper-prices.json').write_text(json.dumps(dict(rows=results,numerators=ledger,totals=full,
        common=normal['common'],controls=checks,cpu_s=process_time()-st),separators=(',',':'))+'\n','ascii')
    print('complete upper forecasts',full,'CPU',round(process_time()-st,2),flush=True)
if __name__=='__main__':main()
