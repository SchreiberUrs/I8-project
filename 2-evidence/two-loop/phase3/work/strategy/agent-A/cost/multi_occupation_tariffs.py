"""Price other polarization multiplicities on the same physical single-charge upper centers."""
from itertools import product
from time import process_time
import argparse,json
from new_center_tariffs import COST,ULTRA,read,check_stop,tariffs,prices
def main():
    ap=argparse.ArgumentParser();ap.add_argument('start',type=int);ap.add_argument('count',type=int);ap.add_argument('--through',type=int,default=7)
    z=ap.parse_args();get=tariffs();hard=read(ULTRA/'rank-three-angular-rule.json')['hard_pairs']
    archive=read(ULTRA/'rank-three-axis-centers.json')['centers']
    fresh=read(COST/'extended-color-centers.json')['centers'];centers=archive+fresh
    pat=read(ULTRA/'five-three-ordinary-exact.json')['pattern']
    pats=[t for t in product(*(range(a+1) for a in pat)) if 1<=sum(t)<=z.through and sum(t)!=3]
    for i in range(z.start,min(z.start+z.count,len(centers))):
        check_stop();target=COST/f'multi-center-tariff-{z.through}-{i}.json'
        if target.exists():continue
        tic=process_time();c=centers[i]
        # Existing new-center receipts number their 40 centers independently.
        local=i if i<len(archive) else i-len(archive)
        rows=prices(local,c,get,hard,pats)
        for r in rows:r['center_set']='old' if i<len(archive) else 'new'
        check_stop();target.write_text(json.dumps(dict(rows=rows,combined_center=i,cpu_s=process_time()-tic),separators=(',',':'))+'\n','ascii')
        print(i,len(rows),'M',round(min(r['total'] for r in rows)/1e6),'CPU',round(process_time()-tic,2),flush=True)
if __name__=='__main__':main()
