"""Transport a harmonic upper to one physical momentum tuple and price its actual external forms."""
from collections import Counter,defaultdict
from functools import cache
from fractions import Fraction as Q
from itertools import product
from math import lcm,gcd
from time import process_time
from unittest.mock import patch
import argparse,json
import new_center_tariffs as base
from mixed_upper_prices import Images,H,C,profile,hc,pad,wedge,stress,cs,coordinates,encode
from passive_ghost_prices import get_tables
from pool_upper_geometry import COST,ULTRA,read,check_stop,options,pool
from rank_three_quadratic_center import det,transpose,image,H as FREQ,PAT,bases,inverse
from joint_upper_currents import pencil,choices,plus

U=(-4,0,2,3)
A=(Q(1,21),0,0,0)
ELL=(0,-Q(1,2),0,Q(1,3))
def fmatrix(z):return [list(map(Q,v)) for v in z]
def centered():
    return {'old':read(ULTRA/'rank-three-axis-centers.json')['centers'],'new':read(COST/'extended-color-centers.json')['centers']}
def fundamental(plane,t,s):
    a,b=(tuple(map(int,x)) for x in bases(4)[plane])
    return tuple(x+t*y for x,y in zip(a,b)),tuple(s*x+y for x,y in zip(a,b))
def primitive(x):
    d=lcm(*(Q(c).denominator for c in x));w=tuple(int(v*d) for v in x)
    g=gcd(*w);g=g if next(v for v in w if v)>0 else -g
    return tuple(v//g for v in w),Q(g,d)
def vertices(cen):
    return [tuple(map(Q,v)) for v in cen['centered_frequencies']]
def nsites(cen):
    mass=pencil(cen);r={}
    for a in choices(PAT,4):
        for b in choices(tuple(v-w for v,w in zip(PAT,a)),2):
            for k,n in plus(mass(a),mass(b)).items():r[k]=max(r.get(k,0),n)
    return 4*(20+sum(r.values()))
class Fields(Images):
    def __init__(self,center,hard,fee):
        super().__init__(center,hard);self.hs=vertices(center);self.fee=fee
    @cache
    def one(self,i,b):
        h=tuple(pad(self.hs[i]));n=wedge(h,hc.form(h[:5],b+(0,)))
        assert n
        d=lcm(*(Q(v).denominator for v in n.values()));n={k:int(v*d) for k,v in n.items()}
        out={}
        for key,(_,ff) in self.paths.items():
            h0=[stress(f,n) for f in ff];c0=[cs(f,n) for f in ff]
            out[key]=([encode(coordinates(*h0)),encode(coordinates(*c0))],
                      [int(bool(h0[z]))+2*int(bool(c0[z])) for z in range(2)])
        return out
    @cache
    def pair(self,i,b,j,c):
        if b==c or i==j:return False
        return bool(det(transpose([self.hs[i],b,self.hs[j],c])))
    def fixed(self,both):
        rd={};ps={};N=len(both);assert N==12
        for key,(bare,_) in self.paths.items():
            j,l=key;rd[j,l,()]=[[],bare];tags=[defaultdict(lambda:H|C),defaultdict(lambda:H|C)]
            for i,b in enumerate(both):
                coords,bits=self.one(i//2,b)[key];rd[j,l,(i,)]=coords
                for z in range(2):tags[z][(i,)]=bits[z]
            for z in range(2):ps[j,z,l]=profile(tags[z],self.root,{})
        allowed=[[self.pair(i//2,b,j//2,c) for j,c in enumerate(both)] for i,b in enumerate(both)]
        @cache
        def get(a,b,remaining):
            live=sorted((i for i,m in enumerate(remaining) if m),key=lambda i:remaining[i],reverse=True)
            mult=tuple(remaining[i] for i in live)
            adj=tuple(sum(1<<k for k,j in enumerate(live) if allowed[i][j]) for i in live)
            return self.fee(a,b,mult,adj)
        return (rd,ps),get
def price(cen,fields,legs,counts,node_counter=None):
    data,get=fields.fixed(legs)
    with patch.object(base,'lines_at',lambda c,h:data):
        ans=base.prices(0,cen,get,None,counts,located=True,node_counter=node_counter)
    assert not any(r['common'] for r in ans)
    return ans
def main():
    p=argparse.ArgumentParser();p.add_argument('origin',choices=['old','new']);p.add_argument('site',type=int)
    p.add_argument('--start',type=int,default=0);p.add_argument('--count',type=int,default=16);z=p.parse_args()
    check_stop();tic=process_time();c= centered();cen=c[z.origin][z.site];T=fmatrix(cen['center']);assert det(T)==1
    hs=vertices(cen);assert all(image(T,tuple(map(int,h)))==g for h,g in zip(FREQ,hs))
    hard=read(ULTRA/'rank-three-angular-rule.json')['hard_pairs'];fee=get_tables();fields=Fields(cen,hard,fee)
    rule=read(COST/'multi-upper-dual-7-24-uniform.json')['variants'][0];groups=defaultdict(list)
    for row in rule['support']:groups[row['origin'],row['ic']].append(row)
    prior=read(COST/'passive-ghost-pure.json')
    old={(k['origin'],k['center'],tuple(v[0])):v[2] for k in prior['rows'] for v in k['individual']}
    geo=pool(cen,options()[1]);nodes=nsites(cen);result=[];checks=0
    for origin,ic in sorted(groups)[z.start:z.start+z.count]:
        check_stop();rows=groups[origin,ic];r=rows[0];v=fundamental(r['plane'],*r['shears'])
        assert all(tuple(image(fmatrix(c[origin][ic]['center']),b))==a for a,b in zip((U,A),v))
        ov=[image(T,b) for b in v];colored=[primitive(b) for b in ov];legs=tuple(x[0] for x in colored)*6
        counts=[tuple(r['counts']) for r in rows];prices=price(cen,fields,legs,counts)
        for occ,rr in zip(counts,prices):
            assert rr['nodes']==nodes
            if (origin,ic)==(z.origin,z.site):
                assert abs(rr['graph']-old[origin,ic,occ])<1;checks+=1
        result.append(dict(origin=origin,index=ic,representatives=[list(map(str,b)) for b in ov],
                           integer_vectors=[v for v,s in colored],scales=[str(s) for v,s in colored],
                           prices=[[r['counts'],r['graph']] for r in prices],nodes=nodes))
        print(origin,ic,len(rows),'trillion',round(sum(r['graph'] for r in prices)/1e12,4),'cpu',round(process_time()-tic,1),flush=True)
    total=sum(v for k in result for occ,v in k['prices']);tag=f'{z.origin}-{z.site}-{z.start}-{z.count}'
    out=dict(origin=z.origin,center=z.site,groups=result,graph=total,common=geo,total=total+geo['total'],
             controls=checks,per_product_nodes=nodes,cpu_s=process_time()-tic)
    check_stop();(COST/('one-center-upper-'+tag+'.json')).write_text(json.dumps(out,separators=(',',':'))+'\n','ascii')
    print('total',out['total'],'nodes',nodes,'CPU',round(out['cpu_s'],2),flush=True)
if __name__=='__main__':main()
