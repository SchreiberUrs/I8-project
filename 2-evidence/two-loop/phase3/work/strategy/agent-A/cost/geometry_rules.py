"""Transport independently normalized strict products to the least-degree common recoil pencils and price them."""
from functools import cache
from time import process_time
import argparse,json,sys
from block_factor import Q,Z,norm
from single_site_tensor import COST,ULTRA,FREQ,PAT,lift,read,check_stop
from one_center_upper import fmatrix,image,primitive,Fields,get_tables,price,nsites,pool,options
from bench_b21_join import single_core

def dictionary(tag):
    if tag in ('line','pencil'):
        f=f'block-factors-{tag}-0.json';fac=read(COST/f);rule=read(COST/fac['source']);basis=rule['bases']
        data=read(COST/'single-site-kernels.json')['frequencies']
        rows=[]
        for t in fac['terms']:
            raw=[]
            for i,v in enumerate(t['coords']):
                u=[int(x,16) for x in v];w=[data[i]['directions'][j]['x'] for j in basis[i]]
                raw.append(lift(i,tuple(sum(k*b[l] for k,b in zip(u,w)) for l in range(3))))
            rows.append((raw,Q(Z(int(t['scalar'][0],16)),Z(int(t['scalar'][1],16)))))
        return f,rule,rows,'large'
    if tag=='small':
        f='single-site-rule-0-cheap.json';u=read(COST/f)['offers'][0];data=read(COST/'single-site-kernels.json')['frequencies']
        rows=[([lift(i,data[i]['directions'][j]['x']) for i,j in enumerate(row['direction_ids'])],Q(Z(row['numerator']))) for row in u['rows']]
    else:
        assert tag.replace('-','').isalnum()
        f=f'ray-exact-upper-4-0-{tag}.json';u=min(read(COST/f)['offers'],key=lambda r:r['total'])
        rows=[([FREQ[j] for j in row['rays']],Q(Z(row['numerator']))) for row in u['rows']]
    return f,u,rows,'small'

class Center:
    def __init__(self,c):
        self.c=c;self.T=fmatrix(c['center']);self.nodes=nsites(c)
        self.fields=Fields(c,read(ULTRA/'rank-three-angular-rule.json')['hard_pairs'],get_tables())
    @cache
    def direction(self,v):
        raw=[sum(Q(str(b))*Z(x) for b,x in zip(row,v)) for row in self.T];p,s=norm(raw)
        return tuple(map(int,p)),s
    def evaluate(self,spec):
        vs,sc=spec;legs=[]
        for m,v in zip(PAT,vs):
            b,s=self.direction(tuple(v));legs.append(b);sc*=s**m
        row=price(self.c,self.fields,tuple(v for b in legs for v in (b,b)),[(0,)*6])[0]
        assert row['nodes']==self.nodes
        return dict(physical=[[hex(x) for x in b] for b in legs],multiplier=[hex(int(sc.p)),hex(int(sc.q))],tariff=row['graph'])

def main():
    ap=argparse.ArgumentParser();ap.add_argument('tag');ap.add_argument('--centers',type=int,default=5);ap.add_argument('--fewest',action='store_true');ap.add_argument('--sample',type=int,default=6)
    z=ap.parse_args();single_core();check_stop();sys.set_int_max_str_digits(0);st=process_time()
    file,rule,raw,kind=dictionary(z.tag);src=read(COST/'projected-poles.json');cands=src['centers'][:z.centers]
    if z.fewest:cands=[c for c in cands if nsites(c)==4*(20+src['minimum_degree'])]
    assert cands and 1<=z.sample<=len(raw)
    sample=sorted({round(j*(len(raw)-1)/max(1,z.sample-1)) for j in range(z.sample)})
    data=[];opt=options()[1]
    for j,c in enumerate(cands):
        check_stop();c0=Center(c);common=pool(c,opt)['total'];rows={i:c0.evaluate(raw[i]) for i in sample}
        est=common+len(raw)*sum(r['tariff'] for r in rows.values())/len(rows)
        data.append((est,j,c0,common,rows))
    est,j,best,common,rr=min(data,key=lambda z:z[0]);terms=[]
    for i,r in enumerate(raw):
        check_stop();terms.append(rr[i] if i in rr else best.evaluate(r))
    total=common+sum(r['tariff'] for r in terms);n=best.nodes;bits=max(abs(int(x,16)).bit_length() for r in terms for b in r['physical'] for x in b)
    out=dict(source=file,center=best.c,initial_centers=len(cands),center_index=j,candidate_estimates=[d[0] for d in data],
             sampled_common_terms=sample,terms=terms,auxiliary=rule['auxiliary'],denominator=rule['denominator'],common=common,
             offers=[dict(kind=kind,name='least-degree pencil / '+z.tag,total=total,products=len(terms),nodes=n*len(terms))],
             per_product_nodes=n,largest_physical_bits=bits,cpu_s=process_time()-st)
    check_stop();(COST/('geometry-upper-'+z.tag+('-fewest' if z.fewest else '')+'.json')).write_text(json.dumps(out,separators=(',',':'))+'\n','ascii')
    print(z.tag,'center',j,'products',len(terms),'nodes/product',n,'actual tariff',total,'max wave bits',bits,'CPU',round(out['cpu_s'],2),flush=True)
if __name__=='__main__':main()
