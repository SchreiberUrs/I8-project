"""Enlarge the raw evaluation minor by independent conserved spectra."""
from B9_ten_basis import *
def run(specs):
    init=json.loads((W/'B9-ten-basis.json').read_bytes());g=triple_graphs(init['count']);old=W/'B9-ten-complete-basis.json'
    if old.is_file():
        prev=json.loads(old.read_bytes());features=prev['features'];prior=prev['rows']
    else:
        features={t:[] for t in init['tags']}
        for j in init['cols']:features[init['tags'][j//2600]].append(j%2600)
        prior=init['rows']
    fs={t:list(ix) for t,ix in features.items()};rng=Random(99083)
    for s,lab in specs:
        tag=f'B9-basis10-7600-{s}-L{lab}'
        if tag not in fs:fs[tag]=sorted(rng.sample(range(2600),680))
        else:fs[tag]=sorted(set(fs[tag])|set(rng.sample(range(2600),1500)))
    tags=list(fs);maps={t:readraw(t) for t in tags}
    order=list(dict.fromkeys(prior+list(range(5300))+list(range(len(g)))))
    out=np.hstack([maps[t][:,ix] for t,ix in fs.items()]);begin=monotonic()
    for count0 in (5300,len(order)):
        vl=np.ascontiguousarray(out[order[:count0]])
        rr=[order[i] for i in pickrows(vl)]
        print('rank',len(rr),'from',count0,'time',round(monotonic()-begin,1),flush=True)
        if len(rr)==3653:break
    assert len(rr)<=3653
    cc=sorted(pickrows(np.ascontiguousarray(out[rr].T)));d=detmod(out[np.ix_(rr,cc)]);assert d
    flat=[(t,j) for t,ix in fs.items() for j in ix];features={t:[] for t in tags}
    for k in cc:
        t,j=flat[k];features[t].append(j)
    doc=dict(count=len(g),tags=init['tags'],r=len(rr),det_mod1009=d,rows=rr,features=features,graphs=[g[j] for j in rr],
        hashes={t:sha256((root/(t+'-out.bin')).read_bytes()).hexdigest() for t in tags},inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),W/'B9-ten-basis.json')})
    old.write_text(json.dumps(doc,separators=(',',':'))+'\n')
    print('certified',len(rr),d,'seconds',round(monotonic()-begin,1),sha256(old.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':run([tuple(map(int,x.split(','))) for x in sys.argv[1:]])

