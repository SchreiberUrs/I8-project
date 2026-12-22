"""Price all five soft occupations using certified nonzero four-leg physical coefficients.

A charged four-leg hard tensor has a nonzero contraction with the fourth
physical irreducible exactly when the published triple image contains its
dual. Different scalar hard products can be used at each soft profile.
"""
from collections import defaultdict
from functools import cache
from itertools import combinations_with_replacement,product
from math import factorial,prod
from time import process_time
import argparse,json
from all_ward_menus import BothMenus,COST,ULTRA,read,shapes,dimension,check_stop
from ward_histogram_capacity import kostka

def quartets():
    z=read(ULTRA/'ward-triplet-image-65521.json');y=read(ULTRA/'ward-triplet-image-1009.json')
    def get(d):
        fields={deg:{ir:f for ir,f,n in vals} for deg,vals in d['physical_fibre']}
        h=set()
        for triple,m,irs in d['rows']:
            for ir in irs:
                fourth=(fields[m][ir],m-4)
                p=tuple(sorted([tuple(t) for t in triple]+[fourth]))
                assert sum(q for f,q in p)==0;h.add(p)
        return h
    out=get(z);assert out==get(y)
    return sorted(out)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--profile',default='seeded-ward-profiles');z=ap.parse_args()
    tic=process_time();m=BothMenus();vals=read(COST/(z.profile+'.json'))['effective_prices']
    types=sorted(m.types);coding={t:1<<(4*j) for j,t in enumerate(types)}
    key=lambda seq:sum(coding[t] for t in seq)
    ix={key(zip(w,q)):i for i,(w,q) in enumerate(zip(m.word,m.q))}
    hard=quartets();hs=[key(s) for s in hard];fees={};worst={};num=0
    for soft in combinations_with_replacement(types,5):
        q=-sum(v for f,v in soft);w=q//2
        if q!=2*w or w not in (2,4,6,8,10):continue
        h=tuple(sorted(4+x for f,x in soft));k=w,h
        p=key(soft);ids=[ix[p+a] for a in hs];num+=1
        if k not in fees:fees[k]=[0.]*5;worst[k]=[None]*5
        for j in range(5):
            c,i=min((vals[i][j],i) for i in ids)
            if c>fees[k][j]:fees[k][j]=c;worst[k][j]=[soft,i]
    rows=[];full=[]
    for w in (2,4,6,8,10):
        bins=[h for ww,h in fees if w==ww]
        for sh in shapes(w):
            d=dimension(sh);di={}
            for h in bins:
                a=tuple(sorted((x for x in h if x),reverse=True));lam=tuple(x for x in sh if x)
                if any(sum(a[:i])>sum(lam[:i]) for i in range(1,6)):continue
                if not lam:k=1
                else:k=kostka(lam,a)
                assert k>0
                di[h]=k*factorial(5)//prod(factorial(h.count(x)) for x in set(h))
            assert sum(di.values())==d
            rank=[max(fees[w,h][j] for h in di) for j in range(5)]
            full.append(dict(w=w,s=sh,full=rank,dimension=d,weight_spaces=[[h,n] for h,n in di.items()]))
        for h in bins:rows.append(dict(w=w,h=h,rates=fees[w,h],worst=worst[w,h]))
        if w in (2,4):
            for j in (0,2,3):
                ck={2:[544522532.1,0,1803312341.1,3368266824.8],4:[463470699.3,0,1540831524.4,3967365776.1]}[w][j]
                print(w,j+3,'histograms cheap',sum(fees[w,h][j]<=ck for h in bins),'of',len(bins),
                      'full shapes',sum(y['w']==w and y['full'][j]<=ck for y in full),flush=True)
    out=dict(profile=z.profile,nonzero_hard_profiles=hard,soft_species_checks=num,occupations=rows,full_shapes=full,cpu_s=process_time()-tic)
    check_stop();(COST/('five-soft-prices-'+z.profile+'.json')).write_text(json.dumps(out,separators=(',',':'))+'\n','ascii')
    print('hard',len(hard),'soft profiles',num,'cpu',round(process_time()-tic,2))
if __name__=='__main__':main()
