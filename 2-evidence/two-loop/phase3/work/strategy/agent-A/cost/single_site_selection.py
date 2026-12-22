"""Select a normalized upper in the hard-current kernels of one shared momentum configuration."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import prod
from time import process_time
import argparse,json
from single_site_tensor import DIMS,PAT,angular,lift,np,COST,ULTRA,check_stop,read
from one_center_upper import centered,Fields,primitive,vertices,price,pool,options,get_tables
from multi_occupation_dual import canonical,coeff
from weighted_hard_basis import pivots,flint_types,verify
from bench_b21_join import single_core
P=1009
def inttable(a):
    s=a.astype(str);return np.array([int(x) for x in s.flat],dtype=object).reshape(s.shape)
def feature(i,r):return [int(v) for v in angular(i,lift(i,r['x']))]
def section(data,version):
    from random import Random
    F=[];active=[]
    for i,d in enumerate(data):
        z=d['directions'];n=DIMS[i];features=[feature(i,r) for r in z];X=np.asarray(np.asarray(features,dtype=object)%P,np.int64)
        rng=Random(5020+19*i+version);jitter=[rng.random() for _ in z]
        if version==0:order=list(range(len(z)))
        else:
            order=sorted(range(len(z)),key=lambda j:(z[j]['cost']+0.7*z[j]['ranks']+jitter[j]*(1.0+version%3),
                 max(abs(v).bit_length() for v in z[j]['physical']),j))
        ids=np.array(order)[pivots(X[order].T,P)[0]].tolist();assert len(ids)==n
        F.append(np.array([features[j] for j in ids],dtype=object));active.append(ids)
    return F,active
def grid(arr,fs,p=0):
    A=arr.reshape(DIMS+(-1,))
    for i,F in enumerate(fs):
        B=np.moveaxis(A,i,0)
        if p:V=(np.asarray(F%p,np.int64)@B.reshape(DIMS[i],-1))%p
        else:V=F@B.reshape(DIMS[i],-1)
        A=np.moveaxis(V.reshape(B.shape),0,i)
    return A.reshape(prod(DIMS),-1)
def oldrows():
    M,V=canonical();rule=read(COST/'multi-upper-dual-7-24-uniform.json')['variants'][0]
    prior=read(COST/'passive-ghost-pure.json');pr={(q['origin'],q['center'],tuple(x[0])):x[2] for q in prior['rows'] for x in q['individual']}
    pc=list(product(*(range(n+1) for n in PAT)));rows=[];fees=[]
    for r in rule['support']:
        t,s=r['shears'];c=r['counts'];a=np.array([prod(coeff(m,k,j,t,s) for m,k,j in zip(PAT,c,d)) for d in pc],dtype=object)
        rows.append(a@M[r['plane']]);fees.append(pr[r['origin'],r['ic'],tuple(c)])
    T=np.vstack((rows,V));ids=list(range(len(rows)))+[len(rows)+i for i,n in rule['auxiliary']]
    verify(T,ids,[int(r['numerator']) for r in rule['support']]+[int(n) for i,n in rule['auxiliary']],int(rule['denominator']))
    return np.array(rows,dtype=object),V,fees,rule
def select(T,order):
    hint=pivots(T,P)[0];return np.array(order)[pivots(T[order][:,hint].T,P)[0]].tolist(),hint
def main():
    ap=argparse.ArgumentParser();ap.add_argument('version',type=int);ap.add_argument('--count',type=int,default=350)
    ap.add_argument('--lock-harmonic',type=int,default=-1);ap.add_argument('--pick',choices=['all','cheap'],default='cheap');z=ap.parse_args();single_core();check_stop();tic=process_time()
    rec=read(COST/'single-site-kernels.json');data=rec['frequencies'];fs,active=section(data,z.version)
    label=z.pick if z.lock_harmonic<0 else 'lock'+str(z.lock_harmonic)
    if z.lock_harmonic>=0:
        for i in (4,5):
            j=z.lock_harmonic;active[i]=[j]*3;fs[i]=np.array([feature(i,data[i]['directions'][j])]*3,dtype=object)
    with np.load(COST/'single-site-exact-tensor.npz') as f:base=inttable(f['tensor']);aux=inttable(f['aux'])
    o,V,oldfees,rule=oldrows();assert np.array_equal(aux,V)
    mod=grid(np.asarray(base%P,np.int64),fs,P);ps=list(product(*(range(n) for n in DIMS)))
    legids=[[active[i][x] for i,x in enumerate(sel)] for sel in ps]
    def heuristic(sel):
        rs=[data[i]['directions'][j] for i,j in enumerate(sel)]
        return sum(m*(r['cost']+0.9*r['ranks']) for m,r in zip(PAT,rs))
    n=len(ps);v=len(V);m=len(o);vr=np.asarray(V%P,np.int64);oldmod=np.asarray(o%P,np.int64)
    by=sorted(range(n),key=lambda k:(heuristic(legids[k]),k))
    order=list(range(n,n+v))+by;first,_=select(np.vstack((mod,vr)),order)
    want=set(j for j in first if j<n)
    if z.pick=='all':want=set(range(n))
    else:want.update(by[:z.count])
    print('basis dim',len(first),'priced candidates',len(want),'CPU',round(process_time()-tic,2),flush=True)
    cen=centered()[rec['site'][0]][rec['site'][1]];fields=Fields(cen,read(ULTRA/'rank-three-angular-rule.json')['hard_pairs'],get_tables())
    previous=COST/'single-site-tariffs.json';price_table=read(previous) if previous.exists() else {}
    # For each coordinate split into pairs. One ordinary pricing call then covers all retained corners of this rectangle.
    groups=defaultdict(list)
    for j in sorted(want):
        ix=tuple(x//2 for x in ps[j]);key=','.join(map(str,legids[j]))
        if key not in price_table:groups[ix].append(j)
    for it,(ix,ids) in enumerate(groups.items()):
        check_stop();fieldspec=[]
        for i,s in enumerate(ix):
            for b in (0,1):
                w=active[i][min(2*s+b,DIMS[i]-1)];fieldspec.append(tuple(data[i]['directions'][w]['physical']))
        patterns=[tuple(m*(v%2) for m,v in zip(PAT,ps[j])) for j in ids]
        rows=price(cen,fields,tuple(fieldspec),patterns)
        for j,r in zip(ids,rows):price_table[','.join(map(str,legids[j]))]=r['graph']
        if it%10==0:
            check_stop();previous.write_text(json.dumps(price_table,separators=(',',':'))+'\n','ascii')
            print('rectangles',it+1,'of',len(groups),'CPU',round(process_time()-tic,2),flush=True)
    check_stop();previous.write_text(json.dumps(price_table,separators=(',',':'))+'\n','ascii')
    # Include all previously purchased rows as fallback under their original momentum geometries.
    candidates=[j for j in range(n) if ','.join(map(str,legids[j])) in price_table]
    newfees=[price_table[','.join(map(str,legids[j]))] for j in candidates];nn=len(candidates);fees=oldfees+newfees
    md=np.vstack((oldmod,mod[candidates],vr));jaux=m+nn
    rational=None;Z,R=flint_types();both=[]
    for single in (True,False):
        allowed=list(range(m,jaux)) if single else list(range(jaux))
        order=list(range(jaux,len(md)))+sorted(allowed,key=lambda i:(fees[i],i))
        subset=md[order];cols=pivots(subset,P)[0]
        ix=np.array(order)[pivots(subset[:,cols].T,P)[0]].tolist()
        assert 375 in cols
        if rational is None:rational=grid(base,fs)
        T=np.vstack([V[i-jaux] if i>=jaux else rational[candidates[i-m]] if i>=m else o[i] for i in ix])
        sol=R(Z(T[:,cols].tolist()).transpose()).solve(R(Z([[80*int(i==375)] for i in cols])),algorithm='dixon')
        nums,den=sol.numer_denom();weights=[int(nums[j,0]) for j in range(len(ix))];den=int(den);verify(T,list(range(len(ix))),weights,den)
        rows=[];au=[];previouscenters=set();purecost=0.;nodes=0
        for i,weight in zip(ix,weights):
            if not weight:continue
            if i>=jaux:au.append([i-jaux,str(weight)]);continue
            purecost+=fees[i]
            if i<m:
                rr=rule['support'][i];previouscenters.add((rr['origin'],rr['ic']))
                rows.append(dict(original=i,numerator=str(weight),forecast=fees[i]))
            else:
                j=candidates[i-m];rows.append(dict(direction_ids=legids[j],numerator=str(weight),forecast=fees[i]))
        prev=read(COST/'pool-multi-upper-dual-7-24-uniform.json')
        centers=set(previouscenters)
        if any('direction_ids' in r for r in rows):centers.add(tuple(rec['site']))
        shared=sum(k['geometry']['total'] for k in prev['centers'] if (k['origin'],k['center']) in centers)
        nr=0
        for r in rows:
            if 'direction_ids' in r:nr+=280
            else:
                oldr=rule['support'][r['original']];ic=oldr['ic'];origin=oldr['origin']
                nr+=nodes_for(origin,ic)
        entry=dict(single=single,rank=len(cols),verified=376,rows=rows,auxiliary=au,denominator=str(den),centers=sorted(centers),
                   numerator_tariff=purecost,geometry_tariff=shared,total=purecost+shared,nodes=nr)
        both.append(entry)
        print('one site' if single else 'pooled','products',len(rows),'sites',len(centers),'nodes',nr,'tariff',entry['total'],'CPU',round(process_time()-tic,2),flush=True)
    check_stop();(COST/f'single-site-rule-{z.version}-{label}.json').write_text(json.dumps(dict(bases=active,offers=both,priced=len(candidates),
          site=rec['site'],cpu_s=process_time()-tic),separators=(',',':'))+'\n','ascii')
from functools import cache
@cache
def nodes_for(origin,ic):
    from one_center_upper import nsites
    return nsites(centered()[origin][ic])
if __name__=='__main__':main()
