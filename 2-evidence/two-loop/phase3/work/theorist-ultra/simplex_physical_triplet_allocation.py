"""Forecast from proved hard-image menus, including six-site patterns with a distinguished seventh degree."""
from simplex_histogram_allocation import *
from ward_split_histograms import fees

def evaluate():
    T=load(ROOT/'simplex-triplet-image-price.json')
    histfees=price_menus(False);allsets=[];certs=[]
    def add_hist(w,label,hs):
        split=[]
        for hist in hs:
            for d in set(hist):
                h=list(hist);h.remove(d);split.append(tuple(h)+(d,))
        allsets.append((w,label,split))
    for w in (2,4,6,8,10):
        hs=list(histfees[w,6])
        add_hist(w,'three-metric-support',[h for h in hs if 8 in h and all(d%2==0 for d in h)])
        for f in (0,2,4,6):add_hist(w,f'residual-parity-{f}',[h for h in hs if sum(d%2 for d in h)==f])
    paths=sorted(ROOT.glob('ward-histogram-*-w*-r*-n*-p*.json'))+sorted(ROOT.glob('ward-split-w*-r*-n*-p*.json'))
    for f in paths:
        b=f.read_bytes();x=json.loads(b);w=x['weight'];D=20-2*w;results=x['results']
        should={','.join(map(str,reversed(k))) for k in combinations_with_replacement(range(9),5) if sum(k)==D}
        if set(results)!=should or any(v['total_rank']!=v['dimension'] for v in results.values()):continue
        pins[f.name]=sha256(b).hexdigest();certs.append(f.name)
        if 'spatial_six_and_seventh' in x:allsets.append((w,f.stem,[tuple(row[0]) for row in x['spatial_six_and_seventh']]))
        else:add_hist(w,f.stem,[tuple(row[0]) for row in x['histograms']])
    extra=[];caps=[]
    for w,tag,split in allsets:
        if not split:continue
        for r in range(3,8):
            price,h=max((min(fees(w,r)[h],histfees[w,r][tuple(sorted(h))][0]),h) for h in split)
            extra.append((w,r,price,tag));caps.append([w,r,tag,price,h])
    z=run(extra);z['proofs']=certs;z['per_family_prices']=caps
    z['input_sha256'][Path(__file__).name]=sha256(Path(__file__).read_bytes()).hexdigest()
    return z

if __name__=='__main__':
    z=evaluate()
    if '--save' in sys.argv:(ROOT/'simplex-physical-triplet-allocation.json').write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print(z['new_lower'],z['total'],len(z['proofs']))
    print([(x['rank'],x['weight'],x['rows'],round(x['per_row']/1e9,6)) for x in z['cells']])

