"""Close newly priced stationary-tree roots under the previously certified Ward implications."""
import json
from time import process_time,perf_counter
from catalytic_seed_diagnostic import extras
from restricted_ward_profiles import (
    np,BothMenus,build,spectator_table,pack_table,capacity_table,central_bounds,
    prepare,solve,read,COST,check_stop)

def main():
    t=process_time();st=perf_counter();m=BothMenus();types=sorted(m.types)
    arch=read(COST/'restricted-ward-profiles.json');base=np.asarray(arch['effective_prices'])
    added=extras(m);assert not set(added)&m.history()[1]
    v=base.copy()
    for i,row in added.items():v[i]=np.minimum(v[i],row)
    changes=[int(n) for n in (v<base).sum(axis=0)]
    print('charged inputs',len(added),'changed pre-closure',changes,flush=True)
    dim,_,sup=spectator_table(types);_,good,_=pack_table(sup);cap,_=capacity_table(good)
    cent,_=central_bounds(types,65521);system,cl,meta=build(m,True,True)
    km,un=prepare(types,cent,meta,system,cl);hs={}
    for j in range(4):
        if changes[j]:v[:,j],hs[j+3]=solve(v[:,j],system,cl,dim,cap,km,un)
        print('rank',j+3,'changes',int((v[:,j]<base[:,j]).sum()),'cpu',round(process_time()-t,1),flush=True)
    v[:,4]=v[:,3]
    out=dict(effective_prices=v.tolist(),known_profiles=arch['known_profiles'],additional_known=len(added),
             added_ids=sorted(added),preclosure_changes=changes,rounds=hs,
             final_changes=(v<base).sum(axis=0).tolist(),cpu_s=process_time()-t,elapsed_s=perf_counter()-st)
    check_stop();(COST/'seeded-ward-profiles.json').write_text(json.dumps(out,separators=(',',':'))+'\n','ascii')
if __name__=='__main__':main()
