"""Transfer checked whole-path orbit exclusions to the eight existing partial-compilation price gates."""
from collections import defaultdict
from time import process_time
import argparse,json
from price_root_profiles import COST,check_stop,read,phase_data
from occupied_flow_prices import collaps
def main():
    ap=argparse.ArgumentParser();ap.add_argument('source');ap.add_argument('target');ap.add_argument('names',nargs='+')
    z=ap.parse_args();assert z.source.isalnum() and z.target.isalnum() and z.source!=z.target;tic=process_time();check_stop()
    data=read(COST/f'uniform-root-{z.source}.json');prev=read(COST/'exterior-flow-allexterior.json')['rows']
    _,phase,g=phase_data();delta=defaultdict(lambda:[0]*25);refs={}
    for name in z.names:
        assert name in ('three-path-cut-pilot/cut-winners.json','endpoint-band-cut-pilot/cut-winners.json',
            'gauge-flow-cut-pilot/cut-winners.json','ghost-extreme-cut-pilot/cut-winners.json','hub-path-cut-pilot/cut-winners.json','whole-path-cut-pilot/cut-winners.json')
        for row in read(COST/name)['rows']:
            key=row['id'],row['mask'];old=tuple(row['old'])
            if key in refs:assert old==refs[key]
            refs[key]=old;delta[key]=list(map(max,delta[key],row['delta']))
    controls=[]
    for r in prev:
        i=r['id'];best=[]
        for rank,win in enumerate(r['winners']):
            unit=[phase[rank]['10']['physical']]*12+[phase[rank]['10']['FP']]*12+[g['10']]
            price=sum(r['components'][rank]);saving=sum(unit[j]*delta[i,m][j] for j,m in enumerate(win) if m>=0)
            assert 0<=saving<=price and all(r['components'][rank][j]+1e-7>=unit[j]*delta[i,m][j] for j,m in enumerate(win) if m>=0)
            best.append(price-saving)
        before=data['rows'][i]['separate'];after=list(map(min,before,best))
        controls.append(dict(id=i,previous=before,selected=after,improved=[u-v for u,v in zip(before,after)]))
        data['rows'][i]['separate']=after
    data.update(hub_sources=z.names,hub_parent=z.source,hub_profiles=controls,hub_native_queries=len(refs),hub_allocation_cpu_s=process_time()-tic)
    check_stop();(COST/f'uniform-root-{z.target}.json').write_text(json.dumps(data,separators=(',',':'))+'\n','ascii')
    print('reduced eight targeted gates; unique profile-mask pairs',len(refs),'largest cell savings',[(r['id'],round(max(r['improved']))) for r in controls],flush=True)
if __name__=='__main__':main()
