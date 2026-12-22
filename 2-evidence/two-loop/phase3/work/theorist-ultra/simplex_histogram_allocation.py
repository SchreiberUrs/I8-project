"""Use only complete raw histogram coverage certificates when repricing the full angular schedule."""
from simplex_reordered_allocation import *
from ward_histogram_orbits import menu
from itertools import combinations_with_replacement

def price_menus(use_triplet):
    load(ROOT/'simplex-adaptive-anchor-price-0246.json')
    menus={(w,r):menu(w,r,True) for w in (2,4,6,8,10) for r in range(3,8)}
    if use_triplet:
        source=load(ROOT/'simplex-triplet-price.json')
        trip=defaultdict(list)
        for w,r,h,m,rate,*details in source['rows']:
            trip[w,r,tuple(sorted(h+[m]))].append((m,rate))
        for (w,r,h),offers in trip.items():
            assert set(m for m,p in offers)==set(h)
            # On each separately distinguished seventh degree the prior adaptive choice still applies.
            old=menus[w,r][h]
            val=min(old[0],max(v for m,v in offers))
            if val<old[0]:menus[w,r][h]=(val,'hard-triplet')
    return menus

def run_hist(use_triplet=False):
    menus=price_menus(use_triplet);rawsets=[]
    for w in (2,4,6,8,10):
        allh=list(menus[w,6])
        rawsets.append((w,'three-metric-support',[h for h in allh if 8 in h and all(d%2==0 for d in h)]))
        for n in (0,2,4,6):
            rawsets.append((w,f'residual-parity-count-{n}',[h for h in allh if sum(d%2 for d in h)==n]))
    records=[]
    for f in sorted(ROOT.glob('ward-histogram-*-w*-r*-n*-p*.json')):
        b=f.read_bytes();x=json.loads(b);w=x['weight'];D=20-2*w;out=x['results']
        shapes={','.join(map(str,reversed(v))) for v in combinations_with_replacement(range(9),5) if sum(v)==D}
        if set(out)!=shapes or any(z['total_rank']!=z['dimension'] for z in out.values()):continue
        pins[f.name]=sha256(b).hexdigest()
        rawsets.append((w,f.stem,[tuple(v[0]) for v in x['histograms']]));records.append(f.name)
    extra=[];offers=[]
    for w,name,hists in rawsets:
        if not hists:continue
        for r in range(3,8):
            limit,h,hard=max((menus[w,r][h][0],h,menus[w,r][h][1]) for h in hists)
            extra.append((w,r,limit,name));offers.append([w,r,name,limit,list(h),hard])
    pins[Path(__file__).name]=sha256(Path(__file__).read_bytes()).hexdigest()
    ans=run(extra)
    ans['complete_histogram_certificates']=records;ans['additional_options']=offers
    ans['triplet_available']=use_triplet
    return ans

if __name__=='__main__':
    flag='--triplet' in sys.argv;z=run_hist(flag)
    if '--save' in sys.argv:(ROOT/('simplex-triplet-allocation.json' if flag else 'simplex-histogram-allocation.json')).write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print(z['new_lower'],z['total'],len(z['complete_histogram_certificates']))
    print([(x['rank'],x['weight'],x['second'],x['rows'],round(x['per_row']/1e9,5)) for x in z['cells']])
