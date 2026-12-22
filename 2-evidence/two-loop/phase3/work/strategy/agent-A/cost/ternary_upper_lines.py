"""Cover a chosen single-center upper by physical products with at most one mixed singleton."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from itertools import product
from math import prod
from random import Random
from time import process_time
import argparse,json,sys
from one_center_upper import COST,ULTRA,check_stop,read,centered,fmatrix,image,primitive,price,Fields,get_tables
from single_site_tensor import lift
from bench_b21_join import single_core
def cover(keys,seconds):
    pts=sorted(keys);n=len(pts);full=(1<<n)-1;by=defaultdict(int)
    for j,v in enumerate(pts):
        for d in range(4):
            k=(d,tuple(v[:d]+v[d+1:]));by[k]|=1<<j
    masks=sorted(set(by.values()),key=lambda m:(-m.bit_count(),m));contains=[[m for m in masks if m&(1<<j)] for j in range(n)]
    classes=[sum(1<<j for j,x in enumerate(pts) if sum(x)%3==c) for c in range(3)]
    def lower(u):return max((u&m).bit_count() for m in classes)
    best=[1<<j for j in range(n)];rng=Random(31201+n)
    for it in range(72):
        rest=full;used=[];order=masks.copy()
        if it:rng.shuffle(order)
        while rest:
            m=max(order,key=lambda v:(rest&v).bit_count());rest&=~m;used.append(m)
        if len(used)<len(best):best=used
    end=process_time()+seconds;memo={};timed=False;visits=0
    def search(u,hist):
        nonlocal best,timed,visits
        visits+=1
        if visits%512==0:
            check_stop()
            if process_time()>end:timed=True
        if timed or len(hist)+lower(u)>=len(best):return
        if not u:best=hist.copy();return
        if memo.get(u,1000)<=len(hist):return
        memo[u]=len(hist);opts=None;best_key=None
        for j in range(n):
            if not (u>>j)&1:continue
            options=sorted(set(m&u for m in contains[j]),key=lambda v:-v.bit_count())
            options=[m for i,m in enumerate(options) if not any((m&o)==m for o in options[:i])]
            val=(len(options),-max(m.bit_count() for m in options))
            if best_key is None or val<best_key:best_key=val;opts=options
            if len(options)==1:break
        for m in opts:search(u&~m,hist+[m])
    search(full,[]);uncovered=full;lines=[]
    for m in best:
        sub=m&uncovered
        if sub:
            lines.append([pts[i] for i in range(n) if sub>>i&1]);uncovered&=~m
    assert not uncovered
    return lines,dict(lower=lower(full),optimal=not timed or lower(full)==len(lines),nodes=visits)
def main():
    p=argparse.ArgumentParser();p.add_argument('version',type=int);p.add_argument('--seconds',type=float,default=1)
    p.add_argument('--mode',default='cheap');z=p.parse_args();sys.set_int_max_str_digits(0);single_core();check_stop();tic=process_time()
    rule=read(COST/f'single-site-rule-{z.version}-{z.mode}.json');assert rule['site']==['old',4];s=rule['offers'][0]
    axes=rule['bases'];lookup=[{j:k for k,j in enumerate(v)} for v in axes]
    cen=centered()['old'][4];T=fmatrix(cen['center']);data=read(COST/'single-site-kernels.json')['frequencies']
    groups=defaultdict(dict);terms=[];controls=[];cohorts=[];bits=0;cost=0.;savings=0
    for row in s['rows']:
        v=tuple(lookup[i][j] for i,j in enumerate(row['direction_ids']));groups[v[:2]][v[2:]]=int(row['numerator'])
    fields=Fields(cen,read(ULTRA/'rank-three-angular-rule.json')['hard_pairs'],get_tables())
    def vector(i,j):return tuple(data[i]['directions'][axes[i][j]]['x'])
    for rep,W in sorted(groups.items()):
        check_stop();lines,info=cover(W,z.seconds);got=Counter();size=0
        for line in lines:
            base=line[0];changed=[j for j in range(4) if len({v[j] for v in line})>1]
            assert len(changed)<=1;d=changed[0] if changed else 0
            fiber=tuple(sum(W[v] for v in line if v[d]==i) for i in range(3))
            unit=tuple(vector(i,j) for i,j in enumerate(rep+base))
            b=tuple(sum(x*vector(d+2,k)[i] for k,x in enumerate(fiber)) for i in range(3))
            terms0=list(unit);terms0[d+2]=b;pr=[primitive(image(T,lift(i,v))) for i,v in enumerate(terms0)]
            legs=tuple(x for x,y in pr);coeff=prod(y**m for (x,y),m in zip(pr,(2,2,1,1,1,1)))
            _,small=primitive(fiber);bits=max(bits,max(abs(t).bit_length() for q in legs for t in q))
            results=price(cen,fields,tuple(v for b0 in legs for v in (b0,b0)),[(0,)*6]);amount=results[0]['graph'];cost+=amount
            terms.append(dict(repeated=rep,base=base,slot=d,multiplier=str(coeff),fiber=[str(v) for v in fiber],
                              physical=[[str(v) for v in b0] for b0 in legs],tariff=amount))
            for i,x in enumerate(fiber):
                k=tuple(i if j==d else v for j,v in enumerate(base));got[k]+=x
            size+=1
        assert all(got[k]==W.get(k,0) for k in product(range(3),repeat=4));savings+=len(W)-size
        cohorts.append(dict(repeated=rep,original=len(W),products=size,**info))
        print('repeats',rep,'products',len(W),'to',size,'certified best one-line cover',info['optimal'],'CPU',round(process_time()-tic,2),flush=True)
    total=cost+s['geometry_tariff'];nodes=280*len(terms)
    check_stop();out=dict(site=rule['site'],source=f'single-site-rule-{z.version}-{z.mode}.json',single_center_pure=s['total'],cohorts=cohorts,
        terms=terms,products=len(terms),nodes=nodes,total=total,numerator_tariff=cost,common=s['geometry_tariff'],
        normalization='multiply each primitive physical reading by multiplier /(4 * denominator)',denominator=s['denominator'],
        largest_physical_bits=bits,auxiliary=s['auxiliary'],cpu_s=process_time()-tic)
    (COST/f'ternary-upper-lines-{z.version}-{z.mode}.json').write_text(json.dumps(out,separators=(',',':'))+'\n','ascii')
    print('strict',len(terms),'elementary',nodes,'max input bits',bits,'conditional total',total,'CPU',round(out['cpu_s'],2),flush=True)
if __name__=='__main__':main()
