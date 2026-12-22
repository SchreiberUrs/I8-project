"""Keep ordinary geometry and independently compare arithmetic-equivalent repeated real-pole numerator prices."""
from functools import cache
from math import isclose
from time import process_time
from collections import Counter
import argparse,json,sys
from one_center_upper import COST,ULTRA,check_stop,read,Fields,price,centered,get_tables,options,pool
from bench_b21_join import single_core

def main():
    ap=argparse.ArgumentParser();ap.add_argument('rule',choices=['hybrid','pencil','fewest']);ap.add_argument('penalties',nargs='+',type=int);z=ap.parse_args()
    single_core();check_stop();sys.set_int_max_str_digits(0);st=process_time()
    src={'hybrid':'hybrid-upper-ray-sparse-1009-0.json','pencil':'block-priced-upper-pencil-0.json','fewest':'geometry-upper-pencil-fewest.json'}[z.rule]
    rule=read(COST/src);cen=rule.get('center',centered()['old'][4]);terms=rule['terms'];fields=Fields(cen,read(ULTRA/'rank-three-angular-rule.json')['hard_pairs'],get_tables())
    common=pool(cen,options()[1])['total'];charges={};values={}
    for gamma in [0]+list(dict.fromkeys(z.penalties)):
        assert gamma>=0;rows=[];uses=Counter()
        def nodes(p,K,n):
            simple=sum(v==1 for v in p.values());higher=sum(v*(v+1)//2 for v in p.values() if v>1)
            jet=1+simple+gamma*higher if gamma else n
            uses[(sum(p.values()),max(p.values(),default=0),n,min(n,jet))]+=1
            return min(n,jet)
        for i,r in enumerate(terms):
            if i%5==0:check_stop()
            legs=tuple(b for row in r['physical'] for b in (tuple(int(x,16) for x in row),)*2)
            v=price(cen,fields,legs,[(0,)*6],node_counter=nodes)[0]
            if gamma==0:assert isclose(v['graph'],r['tariff'],rel_tol=1.e-11,abs_tol=.05),(i,v['graph'],r['tariff'])
            rows.append(v['graph'])
        charges[gamma]=dict(common=common,graph=sum(rows),total=common+sum(rows),local_node_options={'/'.join(map(str,k)):v for k,v in uses.items()})
        values[gamma]=rows
        print(z.rule,gamma,'price',charges[gamma]['total'],'CPU',round(process_time()-st,2),flush=True)
    for g in z.penalties:assert all(a<=b+.1 for a,b in zip(values[g],values[0]))
    check_stop();(COST/f'hermite-upper-{z.rule}.json').write_text(json.dumps(dict(source=src,physical_products=len(terms),charges=charges,
        assumptions='One regular evaluation plus one cleared Laurent jet per real pole. Gamma multiplies triangular repeated-pole arithmetic. Ordinary fallback per paired graph. Common geometry unchanged.',cpu_s=process_time()-st),separators=(',',':'))+'\n','ascii')
if __name__=='__main__':main()
