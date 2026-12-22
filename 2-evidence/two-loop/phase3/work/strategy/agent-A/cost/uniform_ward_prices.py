"""Close conservative full-population pure rates under the checked classical Ward implications."""
from collections import Counter
from time import process_time
from hashlib import sha256
import argparse,json
from restricted_ward_profiles import (np,BothMenus,build,spectator_table,pack_table,capacity_table,
                                     central_bounds,prepare,solve,read,COST,check_stop)
def main():
    p=argparse.ArgumentParser();p.add_argument('--source',default='complete');p.add_argument('--base',default='joint')
    p.add_argument('--target',default='uniform');z=p.parse_args();tic=process_time();m=BothMenus();types=sorted(m.types)
    path=COST/f'uniform-root-{z.source}.json';rows=read(path)['rows'];assert [x['id'] for x in rows]==list(range(len(m.q)))
    old=read(COST/(z.base+'-ward-profiles.json'));baseline=np.asarray(old['effective_prices']);v=baseline.copy()
    raw=np.array([x['separate']+[x['separate'][-1]] for x in rows])
    v=np.where(raw<v*(1-1e-11),raw,v)
    improved=(v<baseline);pre=improved.sum(axis=0).tolist();spec={}
    for s in range(0,10,2):
        chosen=[i for i,word in enumerate(m.word) if word.count('S')==s];spec[s]=improved[chosen].sum(axis=0).tolist()
    print('direct pure rates improve',pre,'by fermion count',spec,flush=True)
    dim,_,sup=spectator_table(types);_,good,_=pack_table(sup);cap,_=capacity_table(good)
    central,_=central_bounds(types,65521);sys,cl,meta=build(m,True,True);km,un=prepare(types,central,meta,sys,cl);rounds={}
    for j in range(4):
        check_stop()
        if pre[j]:v[:,j],rounds[j+3]=solve(v[:,j],sys,cl,dim,cap,km,un)
        print('rank',j+3,'closed improvements',int((v[:,j]<baseline[:,j]).sum()),'CPU',round(process_time()-tic,1),flush=True)
    v[:,4]=v[:,3];assert np.all(v<=baseline)
    result=dict(known_profiles=old['known_profiles'],additional_known=old['additional_known'],uniform_count=len(rows),
        raw_input_sha256=sha256(path.read_bytes()).hexdigest(),effective_prices=v.tolist(),pre=pre,fields=spec,
        final=(v<baseline).sum(axis=0).tolist(),rounds=rounds,cpu_s=process_time()-tic)
    check_stop();(COST/(z.target+'-ward-profiles.json')).write_text(json.dumps(result,separators=(',',':'))+'\n','ascii')
if __name__=='__main__':main()
