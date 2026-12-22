"""Prices for a determinant contraction across two hard legs, with seven complete soft occupations.

Mixed metric/form pairs are orthogonal under the complementary exterior
pairing. Only matching physical species on the two hard legs enter the
flavour-determinant covector, at any ordinary three-plane site.
"""
from collections import defaultdict
from itertools import combinations_with_replacement
from time import process_time
import argparse,json
from all_ward_menus import BothMenus,COST,read,check_stop,costs

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--profile',default='seeded-ward-profiles');z=ap.parse_args()
    tic=process_time();m=BothMenus();v=read(COST/(z.profile+'.json'))['effective_prices'];raw,_=costs(m,v)
    ix={tuple(sorted(zip(word,q))):i for i,(word,q) in enumerate(zip(m.word,m.q))}
    groups=defaultdict(list);types=sorted(m.types)
    for soft in combinations_with_replacement(types,7):
        s=-sum(q for f,q in soft);w=s//2
        if s%2 or w not in (2,4,6,8,10):continue
        h=tuple(sorted(4+q for f,q in soft));groups[w,h].append(soft)
    rows=[];some=0
    for (w,h),softs in groups.items():
        for d in range(5):
            x=4-d;fields=[f for f,q in types if q==x]
            ids={ix[tuple(sorted(soft+((f,x),(f,-x))))] for f in fields for soft in softs}
            fees=[max(v[i][j] for i in ids) for j in range(5)]
            nine=tuple(sorted(h+(d,8-d)));baseline=raw[w,nine]
            assert all(a<=b for a,b in zip(fees,baseline))
            if any(a<b for a,b in zip(fees,baseline)):some+=1
            rows.append(dict(w=w,h=h,d=d,rates=fees,unrestricted=baseline,inputs=len(ids)))
    print('pairs',len(rows),'strictly below raw in any rank',some,flush=True)
    for w,r,cap in ((2,3,544522532.1),(2,5,1694104249.3),(2,6,3368266824.8),(4,3,424360814.9),(4,4,482000000)):
        a=[q for q in rows if q['w']==w and q['rates'][r-3]<=cap<q['unrestricted'][r-3]]
        print(w,r,cap,'new hard-pair readings',len(a),[q['d'] for q in a[:8]],flush=True)
    check_stop();(COST/('det-pair-prices-'+z.profile+'.json')).write_text(json.dumps(dict(profile=z.profile,rows=rows,cpu_s=process_time()-tic),separators=(',',':'))+'\n','ascii')
if __name__=='__main__':main()
