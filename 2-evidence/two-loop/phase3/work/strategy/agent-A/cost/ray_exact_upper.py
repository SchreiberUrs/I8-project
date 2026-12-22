"""Normalize an actual ray-incidence upper, then price its physical fields on the common center."""
from collections import defaultdict
from itertools import product
from math import prod
from time import process_time
import argparse,json,sys
from ray_incidence_screen import grid,dictionary,describe,reduce
from single_site_selection import inttable
from single_site_tensor import COST,ULTRA,check_stop,read,np,FREQ,PAT
from one_center_upper import centered,fmatrix,image,primitive,Fields,get_tables,price,pool,options,nsites
from weighted_hard_basis import pivots,flint_types,verify
from bench_b21_join import single_core
def main():
    ap=argparse.ArgumentParser();ap.add_argument('key');ap.add_argument('--index',type=int,default=0);ap.add_argument('--site',type=int,default=4)
    z=ap.parse_args();assert z.key.replace('-','').isalnum();tic=process_time();single_core();check_stop();sys.set_int_max_str_digits(0)
    src=read(COST/(z.key+'.json'));group=(src['best'] if 'best' in src else src['supporting'])[z.index];support=group['ids']
    tuples,fs=dictionary();site=centered()['old'][z.site];T=fmatrix(site['center']);n=nsites(site);common=pool(site,options()[1])['total']
    with np.load(COST/'single-site-exact-tensor.npz') as f:base=inttable(f['tensor']);V=inttable(f['aux'])
    arr=grid(base,fs);vv=arr[support];matrix=np.vstack((vv,V));p=65521;reduced=np.asarray(matrix%p,np.int64)
    cols=pivots(reduced,p)[0];assert 375 in cols
    offers=[];Z,R=flint_types();mult=len(support);ids=[tuples[j] for j in support]
    dirs=[primitive(image(T,h)) for h in FREQ[:5]];fields=Fields(site,read(ULTRA/'rank-three-angular-rule.json')['hard_pairs'],get_tables())
    cachepath=COST/f'ray-physical-price-{z.site}.json';prior=read(cachepath) if cachepath.exists() else {}
    def tariff(idx):
        need=[i for i in idx if str(support[i]) not in prior]
        # Each frequency sees four available ray directions. Partition each level into disjoint pairs.
        options0=[[j for j in range(5) if j!=i] for i in (0,1,2,3,4,4)]
        groups=defaultdict(list)
        for i in need:
            ix=tuple(v.index(j) for v,j in zip(options0,ids[i]));groups[tuple(j//2 for j in ix)].append((i,ix))
        for k,(b,li) in enumerate(groups.items()):
            check_stop();legs=tuple(dirs[options0[i][2*x+j]][0] for i,x in enumerate(b) for j in (0,1))
            pats=[tuple(n*(x%2) for n,x in zip(PAT,ix)) for i,ix in li]
            cost=price(site,fields,legs,pats)
            for (i,ix),c in zip(li,cost):prior[str(support[i])]=c['graph']
            if k%12==0:cachepath.write_text(json.dumps(prior,separators=(',',':'))+'\n','ascii')
        check_stop();cachepath.write_text(json.dumps(prior,separators=(',',':'))+'\n','ascii')
    def choose(pr):
        order=list(range(mult,len(matrix)))+sorted(range(mult),key=lambda i:(pr(i),i))
        return np.array(order)[pivots(reduced[order][:,cols].T,p)[0]].tolist()
    def solve(selected,name):
        A=matrix[selected];q=R(Z(A[:,cols].tolist()).transpose()).solve(R(Z([[80*int(i==375)] for i in cols])),algorithm='dixon')
        nn,den=q.numer_denom();ns=[int(nn[j,0]) for j in range(len(selected))];den=int(den);verify(A,list(range(len(A))),ns,den)
        active=[i for i,m in zip(selected,ns) if i<mult and m];tariff(active)
        rows=[];aux=[];fee=0.
        for i,m in zip(selected,ns):
            if not m:continue
            if i>=mult:aux.append([i-mult,str(m)]);continue
            tag=ids[i];f=prior[str(support[i])];fee+=f
            scalar=prod(dirs[j][1]**n for j,n in zip(tag,PAT))
            rows.append(dict(id=support[i],rays=tag,numerator=str(m),wave_scale=str(scalar),tariff=f))
        return dict(name=name,kind='small',rank=len(cols),verified=376,products=len(rows),nodes=n*len(rows),numerator_tariff=fee,
                    common=common,total=fee+common,rows=rows,auxiliary=aux,denominator=str(den))
    seq=choose(lambda i:describe(ids[i])['disjoint']);offers.append(solve(seq,'few disjoint pairs'))
    if len(support)<=520:
        tariff(range(mult));seq=choose(lambda i:prior[str(support[i])]);offers.append(solve(seq,'tariff'))
    out=dict(site=['old',z.site],source=z.key,group=z.index,strict_set=len(support),primitive_physical_rays=[(v,str(s)) for v,s in dirs],
             offers=offers,normalization='Use numerator * wave_scale / (4 * denominator) on each fully labelled primitive physical input.',cpu_s=process_time()-tic)
    check_stop();(COST/f'ray-exact-upper-{z.site}-{z.index}-{z.key}.json').write_text(json.dumps(out,separators=(',',':'))+'\n','ascii')
    print('exact',[(r['products'],r['nodes'],r['total']) for r in offers],'rank',len(cols),'CPU',round(out['cpu_s'],2),flush=True)
if __name__=='__main__':main()
