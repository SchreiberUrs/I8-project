"""Price complete additional singleton-mask families on the current purchased lower calibration bottlenecks."""
from functools import cache
from time import process_time
import argparse,json
import numpy as np
from normal_population import merged
from frozen_tree_prices import pattern,reference
from vector_ghost_counts import build_vector
from occupied_flow_prices import run,build
from uniform_root_prices import canonical,unpack
from price_root_profiles import COST,ULTRA,read,phase_data,check_stop
from bench_b21_join import single_core

def main():
    ap=argparse.ArgumentParser();ap.add_argument('label');ap.add_argument('ids',nargs='+',type=int);z=ap.parse_args();assert z.label.isalnum()
    check_stop();single_core();st=process_time();_,_,exe,_,_=build_vector(True);old,_=build();folder=exe.parent
    dic=read(ULTRA/'simplex-global-profile-price-02468.json')['rows'];raw,_=merged('bare');comp,_=merged('compiled')
    _,phase,g=phase_data();out=[];cpu=0.
    @cache
    def rates(n):
        s=str(max(4,n+n%2));return np.array([[phase[j][s]['physical']]*12+[phase[j][s]['FP']]*12+[g[s]] for j in range(4)])
    for i in z.ids:
        check_stop();_,h,q,*_=dic[i];w=''.join(s*n for s,n in zip('HCS',map(int,h.split(','))));bins=reference(w,q)
        masks=sorted({pattern(m,w,q):m for m in range(512)}.values());assert masks[0]==0 and masks[-1]==511
        base=np.zeros((4,25));sep={k:sum((n*rates(len(unpack(s)))*np.array(raw[s]) for s,n in d.items()),base.copy()) for k,d in bins.items()}
        full=sum(sep.values(),base.copy());best=full.copy();wins=np.full((4,25),-1)
        for a in range(0,len(masks),32):
            check_stop();ks=masks[a:a+32];jobs=[f"{j} {w} dressed_{m} tight 0 "+','.join(map(str,q)) for j,m in enumerate(ks)]
            vs,t=run(exe,folder,'active-masks',jobs,50);orig,u=run(old,folder,'active-control',jobs,50);cpu+=t+u
            for m,v,ref in zip(ks,vs,orig):
                for j in (1,13,24):v[j]=ref[j]
                assert all(x<=y for x,y in zip(v,ref))
                if m==0:assert all(x<=y for x,y in zip(v,comp[i]))
                if m==511:
                    assert len(bins[511])==1
                    key,count=next(iter(bins[511].items()));assert count==1 and all(x<=y for x,y in zip(v,raw[key]))
                rem=sum((b for k,b in sep.items() if (k&m)!=m),base.copy())
                fee=rem+rates(9)*v;improve=fee<best;wins=np.where(improve,m,wins);best=np.minimum(best,fee)
        r=dict(id=i,word=w,charges=q,masks=len(masks),labelled_placements=sum(sum(d.values()) for d in bins.values()),cells=best.tolist(),
               selected=best.sum(axis=1).tolist(),winners=wins.tolist())
        out.append(r);print(i,w,'masks',len(masks),'placements',r['labelled_placements'],'rank rates',list(map(round,r['selected'])),'native',round(cpu,2),flush=True)
        check_stop();(COST/'marked-roots-pilot'/('prices-'+z.label+'.json')).write_text(json.dumps(dict(rows=out,native_cpu_s=cpu,
                  python_cpu_s=process_time()-st),separators=(',',':'))+'\n','ascii')
if __name__=='__main__':main()
