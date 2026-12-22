"""Certify an independent ten-leg three-form span before applying physical observations."""
from B9_ten_raw import *
from B9_flint_rank import pickrows,detmod
def readraw(tag):
    path=root/(tag+'-out.bin')
    with path.open('rb') as f:n,k=struct.unpack('<2i',f.read(8))
    assert k==2600 and path.stat().st_size==8+2*n*k
    return np.memmap(path,dtype='<u2',mode='r',offset=8,shape=(n,k))
def build(n):
    G=triple_graphs(n);tags=[f'B9-basis10-{n}-{s}' for s in (53,71)]
    V=np.hstack([readraw(z) for z in tags]);t=monotonic()
    rr=pickrows(V);print('row rank of two raw observations',len(rr),'seconds',round(monotonic()-t,1),flush=True)
    assert len(rr)<=3653
    cc=pickrows(np.ascontiguousarray(V[rr].T));d=detmod(V[np.ix_(rr,cc)]);assert len(rr)==len(cc) and d
    doc=dict(count=n,tags=tags,r=len(rr),det_mod1009=d,rows=rr,cols=cc,graphs=[G[j] for j in rr],frame_hashes={z:sha256((root/(z+'-out.bin')).read_bytes()).hexdigest() for z in tags},
        inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),W/'B9TenRaw.cs',W/'B9_ten_raw.py',W/'B9_flint_rank.py',W/'B9-global-jet-bounds.json')})
    dest=W/'B9-ten-basis.json';dest.write_text(json.dumps(doc,separators=(',',':'))+'\n')
    print('minor',d,'seconds',round(monotonic()-t,1),sha256(dest.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':build(int(sys.argv[1]))

