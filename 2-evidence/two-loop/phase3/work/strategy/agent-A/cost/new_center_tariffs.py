"""Price additional centers conservatively using exact first-source polarization ranks."""
from collections import defaultdict,Counter
from functools import cache
from itertools import product
from math import lcm
from time import process_time
import json,argparse
from higher_upper_price import COST,ULTRA,read,Q,H,C,profile,root_function
from joint_upper_currents import (check_stop,pencil,table,choices,plus,collapse,tariffs,
                                 hc,wedge,upper_pull,scale,RHO,pad,stress,cs)
from hard_pair_images import coordinates,encode

def lines_at(cen,hard):
    k0=[tuple(pad(tuple(hc.geom()[leg]))) for leg in (8,9)]
    ns=[]
    for row in cen['centered_frequencies']:
        h=tuple(pad(tuple(map(Q,row))))
        for rep in ((-4,0,2,3),(Q(1,21),0,0,0)):
            ns.append(wedge(h,hc.form(h[:5],rep+(0,))))
    rdata={};profiles={};root=root_function(cen)
    for j,leg in product(range(2),repeat=2):
        raw=[upper_pull({int(m):Q(v) for m,v in pair[leg].items()},scale(-1,RHO[j])) for pair in hard[j]]
        flux=[wedge(k0[leg],x) for x in raw];den=lcm(*(v.denominator for a in raw+flux for v in a.values()))
        inp=[{k:int(v*den) for k,v in a.items()} for a in raw]
        ff=[{k:int(v*den) for k,v in a.items()} for a in flux]
        tags=[defaultdict(lambda:H|C) for i in range(2)]
        rdata[j,leg,()]=[[],encode(coordinates(*inp))]
        for i,n0 in enumerate(ns):
            d=lcm(*(v.denominator for v in n0.values()))
            n={k:int(v*d) for k,v in n0.items()}
            h=[stress(f,n) for f in ff];c=[cs(f,n) for f in ff]
            for ax in range(2):tags[ax][(i,)]=int(bool(h[ax]))+2*int(bool(c[ax]))
            rdata[j,leg,(i,)]=[encode(coordinates(*h)),encode(coordinates(*c))]
        for ax in range(2):profiles[j,ax,leg]=profile(tags[ax],root,{})
    return rdata,profiles

def prices(ic,cen,get,hard,pats,located=False,node_counter=None):
        rdata,prof=lines_at(cen,hard);mass=pencil(cen);freq=Counter();rows=[]
        @cache
        def flat(a):return tuple(i for i,k in enumerate(a) for _ in range(k))
        def nn(p,K):
            ordinary=sum(p.values())+(1 if all(x==1 for x in p.values()) else 2*K)
            return ordinary if node_counter is None else node_counter(p,K,ordinary)
        @cache
        def local(x,y,m):
            wx,wy=flat(x),flat(y);a,b=len(wx),len(wy)
            n0=nn(plus(mass(collapse(x)),mass(collapse(y))),10)
            nonshared=common=0.
            def lines(j,leg,w,field,ps):
                if len(w)<=1:
                    ans=rdata[j,leg,w][0 if field==H else 1]
                    assert (not ans)==all(p is None for p in ps)
                    if len(ans)==2:
                        assert all((p is None)==(v==0) for p,v in zip(ps,ans))
                    return ans
                ok=[int(p is not None) for p in ps]
                return [2] if all(ok) else ok if any(ok) else []
            def meet(ps):
                xs=[p for p in ps if p is not None]
                return {k:min(v.get(k,0) for v in xs) for k in set.intersection(*(set(v) for v in xs))} if xs else None
            def join(ps,weights):
                xs=[v for v,q in zip(ps,weights) if v is not None and q]
                return {k:max(v.get(k,0) for v in xs) for k in set.union(*(set(v) for v in xs))} if xs else None
            for s,t,fee,eli in get(a,b,m):
                K=min(10,8-a-b+(2 if s==H else 1)+(2 if t==H else 1)+1)
                for j in range(2):
                    ls=[prof[j,ax,0](wx,s) for ax in range(2)]
                    rs=[prof[j,ax,1](wy,t) for ax in range(2)]
                    ns=[0 if l is None or r is None else nn(plus(l,r),K) for l,r in zip(ls,rs)]
                    if a+b==1:common+=sum(1 for k in ns if k)*n0*(fee-eli)
                    else:common+=2*n0*(fee-eli)
                    total=sum(ns)
                    if total:
                        L=lines(j,0,wx,s,ls);R=lines(j,1,wy,t,rs);nnew=total
                        if len(L)==2 or len(R)==2:
                            if len(L)==len(R)==2:
                                x,y=meet(ls),meet(rs)
                                if L[0]*R[0]+L[1]*R[1]==0:y=None
                            elif len(L)==2:x,y=meet(ls),join(rs,L)
                            else:x,y=join(ls,R),meet(rs)
                            nnew=0 if x is None or y is None else min(total,nn(plus(x,y),K))
                        assert nnew<=total
                        if total>nnew:freq[str((a,b,s,t))]+=1
                        nonshared+=nnew*eli
            return nonshared,common
        for c in pats:
            row=table(c);charges=[0.,0.];roots={}
            for x in choices(row,4):
                rest=tuple(a-b for a,b in zip(row,x));px=mass(collapse(x))
                for y in choices(rest,2):
                    remaining=tuple(a-b for a,b in zip(rest,y))
                    m=remaining if located else tuple(sorted((v for v in remaining if v),reverse=True))
                    g,comm=local(x,y,m);charges[0]+=g;charges[1]+=comm
                    for z,o in plus(px,mass(collapse(y))).items():roots[z]=max(roots.get(z,0),o)
            pair=tuple(cen['color_pair']);isold=False
            rows.append(dict(ic=ic,pair=pair,counts=c,graph=charges[0],common=charges[1],
                    total=sum(charges),nodes=4*(20+sum(roots.values())),incumbent=isold))
        return rows

def main():
    ap=argparse.ArgumentParser();ap.add_argument('start',type=int);ap.add_argument('count',type=int)
    ap.add_argument('--historical',action='store_true');z=ap.parse_args();tic=process_time();get=tariffs()
    path=ULTRA/'rank-three-axis-centers.json' if z.historical else COST/'extended-color-centers.json'
    centers=read(path)['centers'];hard=read(ULTRA/'rank-three-angular-rule.json')['hard_pairs']
    ref=read(COST/'hard-pair-candidate-upper-prices.json')['rows'] if z.historical else []
    pat=read(ULTRA/'five-three-ordinary-exact.json')['pattern'];pats=[w for w in product(*(range(u+1) for u in pat)) if sum(w)==3]
    for ic in range(z.start,min(z.start+z.count,len(centers))):
        check_stop();file=COST/('new-center-tariff-'+('control-' if z.historical else '')+str(ic)+'.json')
        if file.exists():continue
        start=process_time();rows=prices(ic,centers[ic],get,hard,pats)
        diff=[]
        if z.historical:
            old=[a for a in ref if a['ic']==ic];assert len(rows)==len(old)==30
            for u,v in zip(rows,old):
                assert list(u['counts'])==v['counts'] and u['nodes']==v['nodes']
                assert u['total']+1>=v['total'] and abs(u['common']-v['common'])<1
                diff.append(u['total']-v['total'])
        out=dict(rows=rows,coarse=True,cpu_s=process_time()-start,control_deltas=diff)
        check_stop();file.write_text(json.dumps(out,separators=(',',':'))+'\n','ascii')
        print(ic,'prices',round(min(r['total'] for r in rows)),round(max(r['total'] for r in rows)),
            'control excess range',tuple(round(x) for x in (min(diff),max(diff))) if diff else 'n/a','CPU',round(out['cpu_s'],2),flush=True)
if __name__=='__main__':main()
