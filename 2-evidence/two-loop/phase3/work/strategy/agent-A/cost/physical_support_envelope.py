"""Count regular physical measurements from the common real divisor of the surviving stationary currents per hard product."""
from collections import Counter
from functools import cache
from itertools import product
from time import process_time
import argparse,json,sys
from one_center_upper import COST,ULTRA,check_stop,read,Fields,centered,nsites,options,pool
from higher_upper_price import H,C
from joint_upper_currents import choices,table,plus
from bench_b21_join import single_core

def routes():
    t=table((0,)*6);ans=[]
    for x in choices(t,4):
        rem=tuple(a-b for a,b in zip(t,x))
        for y in choices(rem,2):
            def flat(v):return tuple(i for i,n in enumerate(v) for _ in range(n))
            ans.append((flat(x),flat(y)))
    return ans
def main():
    ap=argparse.ArgumentParser();ap.add_argument('tag',choices=['fewest','pencil','hybrid']);z=ap.parse_args()
    single_core();check_stop();sys.set_int_max_str_digits(0);st=process_time()
    src={'fewest':'geometry-upper-pencil-fewest.json','pencil':'block-priced-upper-pencil-0.json','hybrid':'hybrid-upper-ray-sparse-1009-0.json'}[z.tag]
    rule=read(COST/src);c=rule.get('center',centered()['old'][4]);upper=nsites(c);terms=rule['terms'];hard=read(ULTRA/'rank-three-angular-rule.json')['hard_pairs']
    fs=Fields(c,hard,None);rt=routes();geo=c.get('color_pair');out=[]
    # With no current-species pruning all four degree lists independently recover the universal envelope.
    from new_center_tariffs import pencil,collapse
    mass=pencil(c);allroots={}
    def occupation(x):return tuple(sum(int(k==i) for k in x) for i in range(12))
    for x,y in rt:
        p=plus(mass(collapse(occupation(x))),mass(collapse(occupation(y))))
        for l,m in p.items():allroots[l]=max(m,allroots.get(l,0))
    assert upper==4*(20+sum(allroots.values()))
    for term in terms:
        check_stop();legs=tuple(b for r in term['physical'] for b in [tuple(int(v,16) for v in r)]*2)
        (rd,prof),_=fs.fixed(legs);vals=[];checks=[]
        for j,ax in product(range(2),repeat=2):
            orders={};struct=0;perroute=0
            @cache
            def available(leg,x):
                ps=[prof[j,ax,leg](x,s) for s in (H,C)];non=[r for r in ps if r is not None]
                if not non:return None
                out={}
                for r in non:
                    for l,k in r.items():out[l]=max(out.get(l,0),k)
                if len(x)==1 and not non:raise AssertionError
                return out
            for x,y in rt:
                l=available(0,x);r=available(1,y)
                if l is None or r is None:continue
                struct+=1
                for k in l.keys()|r.keys():orders[k]=max(orders.get(k,0),l.get(k,0)+r.get(k,0))
            assert struct and all(m<=allroots[k] for k,m in orders.items())
            vals.append(20+sum(orders.values()));checks.append(struct)
        out.append(dict(nodes=vals,admissible_routes=checks));assert sum(vals)<=upper
    nodes=sum(sum(r['nodes']) for r in out);price=next(v['total'] for v in rule['offers'] if v['kind']==('small' if z.tag=='hybrid' else 'large'))
    result=dict(source=src,products=len(terms),price_reference=price,universal_nodes=upper*len(terms),nodes=nodes,
         ordinary_normal_allowance=20,total_routes=len(rt),rows=out,rows_with_smaller_support=sum(sum(r['nodes'])<upper for r in out),cpu_s=process_time()-st)
    check_stop();(COST/f'physical-support-envelope-{z.tag}.json').write_text(json.dumps(result,separators=(',',':'))+'\n','ascii')
    print(z.tag,'regular support',nodes,'universal',upper*len(terms),'improved products',result['rows_with_smaller_support'],'CPU',round(result['cpu_s'],2),flush=True)
if __name__=='__main__':main()
