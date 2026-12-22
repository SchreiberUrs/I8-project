"""Reallocate the direct A22 cells after including individually verified nine-field families."""
from simplex_lower_price import *
import ast

def allocation(extra=()):
    baseline=load(TRACK/'A0022-number-select.json');old=baseline['results']['direct']
    prior=defaultdict(list)
    for (n,f,w,r,chart,tag),v in baseline['per_chart']:
        if tag=='direct':prior[n,w,r].append((v[0],chart,f,v[1],v[2]))
    sources=('simplex-expanded-price.json','simplex-mixed-price.json','simplex-metric-form-price.json','simplex-three-metrics-price.json')
    for nm in sources:
        for key,v in load(ROOT/nm)['per_charge_caps'].items():
            w,r,f,a=ast.literal_eval(key);prior[9,w,r].append(tuple(v))
    for w in (2,4,6,8,10):
        k=20-2*w
        proof=load(ROOT/(f'ward-three-graviton-orbits-{k}-all-65521.json' if k else 'ward-three-gravitons-degree-0-65521.json'))['results']
        from itertools import combinations_with_replacement
        shapes=sum(sum(v)==k for v in combinations_with_replacement(range(9),5))
        assert len(proof)==shapes
        assert all(v.get('total_rank',v.get('total_ranks',[0])[-1])==v['dimension'] for v in proof.values())
    for w,r,offer in extra:prior[9,w,r].append(tuple(offer))
    F=load(TRACK/'A0022-fixed-parity.json')['arities'];new=0;cells=[]
    previous=load(ROOT/'simplex-metric-form-price.json')
    for row,oldcell in zip(old['allocations'],previous['cells'],strict=True):
        w,r,t=row['boost'],row['rank'],row['second'];sub=[]
        for rank in range(3,r+1):
            best=[]
            for n in range(4,10):
                if prior[n,w,rank]:best.append(min(prior[n,w,rank]))
                elif w>min(2*(n-int(f))+1.5*int(f) for f in F[str(n)]['fixed_particle_patterns']):best.append((0,'empty',0,'',[]))
                else:break
            if len(best)==6:sub.append(max(best))
        offer=max(sub) if len(sub)==r-2 else (1e99,'unknown')
        per=min(row['per_row'],offer[0]) if not t else row['per_row']
        new+=row['rows']*per
        cells.append(dict(rank=r,weight=w,second=t,rows=row['rows'],per_row=per,old_cell=oldcell['new'],offer=offer,
                          saving_from_memo64=row['rows']*(oldcell['new']-per)))
    up=load(ROOT/'five-three-merger-species.json')['upper_seconds']
    pins[Path(__file__).name]=sha256(Path(__file__).read_bytes()).hexdigest()
    return dict(input_sha256=pins.copy(),cells=cells,previous_lower=previous['new_lower'],new_lower=new,periods=old['periods'],
                upper=up,total=up+new+old['periods'],saving_from_memo64=previous['new_lower']-new)
if __name__=='__main__':
    z=allocation()
    if '--save' in sys.argv:(ROOT/'simplex-three-metrics-proved-price.json').write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print('lower',z['new_lower'],'complete',z['total'],'saved',z['saving_from_memo64'])
    print([(c['rank'],c['weight'],c['rows'],round(c['per_row']/1e9,5),c['offer'][1]) for c in z['cells'] if c['saving_from_memo64']>0.01])

