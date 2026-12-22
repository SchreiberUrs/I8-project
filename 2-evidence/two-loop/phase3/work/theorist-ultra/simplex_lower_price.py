"""Independent lower recalculation from archived A22 profile counts, keeping its cell ordering and capacities."""
from pathlib import Path
from collections import defaultdict
from hashlib import sha256
import json,os,sys
ROOT=Path(__file__).resolve().parent;TRACK=ROOT.parent.parent/'loop'/'two-loop-A'/'work'
sys.path.insert(0,str(TRACK));sys.path.insert(0,os.environ.get('I8_FLINT_PATH',''))
from A0022_chart_prices import params
pins={}
def load(p):
    b=p.read_bytes();pins[p.name]=sha256(b).hexdigest();return json.loads(b)
def run(save):
    original=load(TRACK/'A0022-number-select.json');P={r:params(r)[1] for r in range(3,8)}
    old=original['results']['direct'];uses=defaultdict(list);cp=defaultdict(list);rows=defaultdict(int)
    for (n,f,w,r,chart,tag),v in original['per_chart']:
        if tag=='direct':uses[n,w,r].append((v[0],chart,f,v[1],v[2]))
    for kind in ('two','extreme'):
        raw=load(TRACK/('A0022-number-'+kind+'.json'))
        for w,k,q,bc,cc in raw['all_orbits']:
            h,c,f=map(int,k.split(','))
            if h+c+f!=9:continue
            assert f in (2,8);v=q[h+c:]
            for a in (1,3):
                if -a not in v or a not in v:continue
                for r in P:
                    cp[w,r,f,a].append((P[r](k,cc),'fixed-psi-'+str(a),f,k,q))
    for (w,r,f,a),v in cp.items():uses[9,w,r].append(max(v));rows[w,r,f,a]=len(v)
    F=load(TRACK/'A0022-fixed-parity.json')['arities'];new=0;cells=[]
    for v in old['allocations']:
        w,r,t=v['boost'],v['rank'],v['second'];sub=[]
        for rank in range(3,r+1):
            best=[]
            for n in range(4,10):
                if uses[n,w,rank]:best.append(min(uses[n,w,rank]))
                elif w>min(2*(n-int(f))+1.5*int(f) for f in F[str(n)]['fixed_particle_patterns']):best.append((0,'empty',0,'',[]))
                else:break
            if len(best)==6:sub.append((max(best),rank))
        offer,rr=max(sub) if len(sub)==r-2 else ((1e99,'unknown',0,'',[]),r)
        p=min(v['per_row'],offer[0]) if not t else v['per_row'];new+=v['rows']*p
        cells.append(dict(rank=r,boost=w,second=t,rows=v['rows'],previous=v['per_row'],new=p,offer=offer,limiting_rank=rr,saved=v['rows']*(v['per_row']-p)))
    up=load(ROOT/'five-three-merger-species.json')['upper_seconds'];total=new+up+old['periods']
    z=dict(input_sha256=pins,lower_capacity=sum(a['rows'] for a in cells),allocations=cells,previous_lower=old['lower'],new_lower=new,lower_savings=old['lower']-new,periods=old['periods'],upper=up,complete_seconds=total,profile_counts={str(k):v for k,v in rows.items()})
    if save:(ROOT/'simplex-lower-price.json').write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print('lower',new,'saving',old['lower']-new,'total',total,'changed cells',[(x['rank'],x['boost'],x['offer'][:4],x['saved']) for x in cells if x['saved']],flush=True)
if __name__=='__main__':run('--save' in sys.argv)

