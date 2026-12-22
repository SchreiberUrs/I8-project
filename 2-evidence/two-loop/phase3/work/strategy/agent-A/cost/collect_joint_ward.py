"""Collect certified two-prime Ward price events and propagate the existing one-sign rules."""
from collections import Counter
from time import process_time
from hashlib import sha256
import json
from restricted_ward_profiles import (np,BothMenus,build,spectator_table,pack_table,capacity_table,
    central_bounds,prepare,solve,read,COST,check_stop)
def main():
    t=process_time();m=BothMenus();types=sorted(m.types)
    src=read(COST/'seeded-ward-profiles.json');base=np.asarray(src['effective_prices']);v=base.copy();trials=Counter();inputs={}
    for path in sorted(COST.glob('joint-ward-sweep-w*-r*.json')):
        check_stop();z=read(path);w,r=z['w'],z['rank']
        assert z['primes']==[65521,65519] and z['script_sha256']==sha256((COST/'joint_signed_ward.py').read_bytes()).hexdigest()
        for a in z['trials']:
            f=a['fee'];ii=a['added'];assert all(-sum(m.q[i])==2*w and base[i,r-3]>f for i in ii)
            if ii:v[ii,r-3]=np.minimum(v[ii,r-3],f)
        trials[w,r]=len(z['trials']);inputs[path.name]=sha256(path.read_bytes()).hexdigest()
    pre=(v<base).sum(axis=0).tolist()
    dim,_,sup=spectator_table(types);_,good,_=pack_table(sup);cap,_=capacity_table(good)
    central,_=central_bounds(types,65521);sys,cl,meta=build(m,True,True);km,un=prepare(types,central,meta,sys,cl);rounds={}
    for j in range(4):
        check_stop()
        if pre[j]:v[:,j],rounds[j+3]=solve(v[:,j],sys,cl,dim,cap,km,un)
        print('rank',j+3,'initial',pre[j],'final',int((v[:,j]<base[:,j]).sum()),'CPU',round(process_time()-t,1),flush=True)
    v[:,4]=v[:,3];assert np.all(v<=base)
    out=dict(known_profiles=src['known_profiles'],additional_known=src['additional_known'],effective_prices=v.tolist(),
             sweep_thresholds={str(k):n for k,n in trials.items()},inputs=inputs,pre=pre,final=(v<base).sum(axis=0).tolist(),
             closure_rounds=rounds,cpu_s=process_time()-t)
    check_stop();(COST/'joint-ward-profiles.json').write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':main()
