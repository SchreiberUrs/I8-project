"""Price selected physical rules on the linear split-normal pencil, including strict upper support and exact transported waves."""
from time import process_time
from functools import cache
import argparse,json,sys
from geometry_rules import COST,ULTRA,read,check_stop,dictionary,Center,PAT,options,pool
from one_center_upper import centered,price,primitive,image,fmatrix
from rank_three_quadratic_center import inverse
from block_factor import Q,Z,norm
from bench_b21_join import single_core

def main():
    ap=argparse.ArgumentParser();ap.add_argument('rule',choices=['pencil','hybrid']);ap.add_argument('center');z=ap.parse_args()
    check_stop();single_core();sys.set_int_max_str_digits(0);st=process_time()
    pre=read(COST/'linear-normal-pencil.json');cand=next(c for c in pre['centers'] if c['name']==z.center);assert cand['normal_mass_collisions']==0
    site=cand['geometry'];geo=Center(site);common=pool(site,options()[1])['total']
    if z.rule=='pencil':
        src,meta,raw,kind=dictionary('pencil');rows=[geo.evaluate(r) for r in raw]
    else:
        src='hybrid-upper-ray-sparse-1009-0.json';meta=read(COST/src);kind='small';prev=meta['center'];P=inverse(fmatrix(prev['center']));rows=[]
        for t in meta['terms']:
            check_stop();mult=Q(Z(int(t['multiplier'][0],16)),Z(int(t['multiplier'][1],16)));legs=[]
            for i,(n,b) in enumerate(zip(PAT,t['physical'])):
                strict=image(P,tuple(int(x,16) for x in b));v,scale0=primitive(strict)
                phys,sc=geo.direction(v);mult*=Q(str(scale0))**n*sc**n;legs.append([hex(a) for a in phys])
            rows.append(dict(physical=legs,multiplier=[hex(int(mult.p)),hex(int(mult.q))]))
    @cache
    def amount(mults,K):
        return sum(mults)+(1 if all(a==1 for a in mults) else K)
    for r in rows:
        check_stop();legs=tuple(b for v in r['physical'] for b in [tuple(int(a,16) for a in v)]*2)
        result=price(site,geo.fields,legs,[(0,)*6],node_counter=lambda p,K,n:amount(tuple(sorted(p.values())),K))[0]
        if 'tariff' in r:assert result['graph']<=r['tariff']+.015
        r['tariff']=result['graph']
    total=common+sum(r['tariff'] for r in rows);N=cand['regular_nodes_per_strict'];reduced=N-4
    # The reduced support has distinct rational nodes available separately at each recoil for this divisor.
    certified=False
    controls=COST/'linear-normal-controls.json'
    if controls.exists() and cand['name']==pre['test_center']:
        d=read(controls);assert all(len(x['nodes'])*4==reduced for x in d['shortened_directions']);certified=True
    maxbits=max(abs(int(v,16)).bit_length() for r in rows for b in r['physical'] for v in b)
    offers=[dict(name='single rational normal pole / '+z.rule,kind=kind,products=len(rows),nodes=N*len(rows),total=total)]
    out=dict(source=src,center=site,linear_center=z.center,denominator=meta['denominator'],auxiliary=meta['auxiliary'],terms=rows,common=common,
        per_product_nodes=N,shortened_support=reduced*len(rows) if certified else None,
        support_note='ordinary tariff uses regular integer nodes on the full divisor. The shorter rational schedule has a separate coefficient-height sensitivity.',
        offers=offers,largest_physical_bits=maxbits,cpu_s=process_time()-st)
    check_stop();(COST/f'linear-upper-{z.rule}-{z.center}.json').write_text(json.dumps(out,separators=(',',':'))+'\n','ascii')
    print('linear normal',z.rule,z.center,'full nodes',N*len(rows),'short',out['shortened_support'],'total',total,'wave bits',maxbits,'cpu',out['cpu_s'],flush=True)
if __name__=='__main__':main()
