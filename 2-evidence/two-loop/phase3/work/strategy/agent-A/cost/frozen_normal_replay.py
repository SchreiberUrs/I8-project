"""Reconcile all 1,080 frozen masks with the current raw census, coherent joins and marked-root branches."""
from collections import defaultdict
from functools import cache
from time import process_time
import argparse,json
import numpy as np
from normal_population import merged
from occupied_flow_prices import run,build,exterior
from exterior_population import fetch,cachefile
from ghost_extreme_flow import compileall
from frozen_tree_prices import reference
from uniform_root_prices import unpack
from price_root_profiles import COST,read,phase_data,check_stop
from bench_b21_join import single_core

def main():
    ap=argparse.ArgumentParser();ap.add_argument('source');ap.add_argument('target');ap.add_argument('--marked',nargs='*',default=[])
    z=ap.parse_args();assert all(a.isalnum() for a in [z.source,z.target,*z.marked]) and z.target!=z.source
    check_stop();single_core();st=process_time();orig,ext,normal,_,_=compileall(True);folder=normal.parent
    source=read(COST/f'uniform-root-{z.source}.json');oldrows=read(COST/'exterior-flow-allexterior.json')['rows']
    names={(u['word'],tuple(u['charges'])):u['id'] for u in oldrows}
    jobs=(ext.parent/'compiledallexterior.in').read_text().splitlines()
    ext_out=(ext.parent/'compiledallexterior.out').read_text().splitlines()
    old_out=(ext.parent/'standard-compiledallexterior.out').read_text().splitlines()
    assert len(jobs)==len(ext_out)==len(old_out)==1080;items=[];first={}
    for k,(line,x,y) in enumerate(zip(jobs,ext_out,old_out)):
        j,w,s,t,off,charges=line.split();id=names[w,tuple(map(int,charges.split(',')))];m=int(s.split('_')[1])
        a=list(map(int,x.split()));b=list(map(int,y.split()));assert int(j)==a[0]==b[0]==k
        v=a[1:];r=b[1:]
        for h in (1,13,24):v[h]=r[h]
        assert all(a<=b for a,b in zip(v,r));items.append((id,m));first[id,m]=v
    file=folder/'all-frozen-numeric.json';cpu=0.
    if file.exists():vv=read(file)['values']
    else:
        vv=[]
        for a in range(0,len(jobs),80):
            check_stop();batch=[str(j)+' '+s.split(' ',1)[1] for j,s in enumerate(jobs[a:a+80])]
            v,t=run(normal,folder,'frozen-all',batch,55);vv.extend(v);cpu+=t
        check_stop();file.write_text(json.dumps(dict(values=vv,native_cpu_s=cpu),separators=(',',':'))+'\n','ascii')
    assert len(vv)==len(jobs);cur={}
    for key,v in zip(items,vv):
        for h in (1,13,24):v[h]=first[key][h]
        assert all(x<=y for x,y in zip(v,first[key]));cur[key]=np.array(v)
    for nm in ('three-path-cut-pilot','endpoint-band-cut-pilot','gauge-flow-cut-pilot','vector-ghost-pilot','stationary-ghost-pilot','correlated-hubs-pilot'):
        path=COST/nm/'cut-winners.json'
        if not path.exists():continue
        for r in read(path)['rows']:
            key=r['id'],r['mask'];assert first[key]==r['old']
            cur[key]=np.minimum(cur[key],r['after'])
    marked=defaultdict(list)
    for nm in z.marked:
        for r in read(COST/'marked-roots-pilot'/f'prices-{nm}.json')['rows']:marked[r['id']].append((nm,np.array(r['cells'])))
    _,digest=exterior(build()[0]);original=fetch(cachefile(ext.parent,digest,'bare'));raw,stats=merged('bare')
    _,phase,g=phase_data()
    @cache
    def rate(n):
        s=str(max(4,n+n%2));return np.array([[phase[j][s]['physical']]*12+[phase[j][s]['FP']]*12+[g[s]] for j in range(4)])
    receipts=[]
    for r in oldrows:
        check_stop();i=r['id'];w=r['word'];q=r['charges'];bins=reference(w,q);masks=r['masks'];base=np.zeros((4,25))
        def best(offered,tree):
            sep={s:sum((c*np.array(tree[k])*rate(len(unpack(k))) for k,c in dic.items()),base.copy()) for s,dic in bins.items()}
            tot=sum(sep.values(),base.copy());best=tot.copy();wins=np.full((4,25),-1)
            for m in masks:
                complement=sum((u for s,u in sep.items() if (s&m)!=m),base.copy())
                fee=complement+rate(9)*offered[i,m];lower=fee<best;best=np.minimum(best,fee);wins=np.where(lower,m,wins)
            return best,wins
        oldbest,_=best(first,original)
        assert np.allclose(oldbest,r['components'],rtol=1e-11,atol=.02),(i,float(abs(oldbest-r['components']).max()))
        new,wins=best(cur,raw);frozen=new.sum(axis=1).tolist();assert np.all(new<=oldbest+.02)
        marks={}
        for j,(nm,b) in enumerate(marked[i]):
            condition=b<new;marks[nm]=int(np.count_nonzero(condition));wins=np.where(condition,-2-j,wins);new=np.minimum(new,b)
        before=source['rows'][i]['separate'];after=list(map(min,before,new.sum(axis=1)))
        receipts.append(dict(id=i,before=before,selected=after,frozen=frozen,changed_cells=marks,winners=wins.tolist(),cells=new.tolist()))
        source['rows'][i]['separate']=after
    # Additional priced gates have no entry in the original eight-mask portfolio.
    for i in sorted(set(marked)-{r['id'] for r in oldrows}):
        choices=marked[i];best=np.minimum.reduce([b for nm,b in choices])
        before=source['rows'][i]['separate'];after=list(map(min,before,best.sum(axis=1)))
        receipts.append(dict(id=i,before=before,selected=after,additional_marked_sources=[nm for nm,b in choices],cells=best.tolist()))
        source['rows'][i]['separate']=after
    source.update(complete_frozen_masks=len(items),frozen_normal_parent=z.source,frozen_receipts=receipts,marked_sources=z.marked,
                  frozen_local_native_s=cpu,frozen_local_python_s=process_time()-st)
    check_stop();(COST/f'uniform-root-{z.target}.json').write_text(json.dumps(source,separators=(',',':'))+'\n','ascii')
    print('all masks',len(items),'eight actual gates',[(r['id'],round(max(x-y for x,y in zip(r['before'],r['selected'])))) for r in receipts],
          'CPU',cpu,round(process_time()-st,2),flush=True)
if __name__=='__main__':main()
