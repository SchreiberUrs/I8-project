"""Look for residual raw directions using dense fibre combinations; certify with uncombined coordinates."""
from B9_ten_increment import *
def add(tags):
    path=W/'B9-ten-complete-basis.json';d=json.loads(path.read_bytes());g=triple_graphs(d['count'])
    order=d.get('minor_order',[(t,j) for t,cs in d['features'].items() for j in cs]);rr=d['rows'];maps={t:readraw(t) for t in set(tags)|{t for t,j in order}}
    t=monotonic();A=np.column_stack([maps[k][:,j] for k,j in order]);rng=np.random.default_rng(92161+len(rr))
    Z=np.hstack([multiply(maps[k],rng.integers(0,P,size=(2600,36),dtype=np.uint16)) for k in tags])
    Y=solve(A[rr],Z[rr]);diff=(Z.astype(np.int32)-multiply(A,Y).astype(np.int32))%P
    assert not diff[rr].any();er=pickrows(diff);q=len(er);print('dense increase',q,'seconds',round(monotonic()-t,1),flush=True)
    if not q:return
    assert len(rr)+q<=3653
    left=solve(A[rr].T,A[er].T).T
    R=np.hstack([(maps[k][er].astype(np.int32)-multiply(left,maps[k][rr]).astype(np.int32))%P for k in tags])
    pc=sorted(pickrows(R.T));assert len(pc)==q;minor=detmod(R[:,pc]);assert minor
    olddet=d['det_mod1009'];rr=rr+er;order=list(order)+[(tags[i//2600],i%2600) for i in pc];fs={}
    for k,j in order:fs.setdefault(k,[]).append(j)
    d.update(r=len(rr),rows=rr,graphs=[g[i] for i in rr],features=fs,minor_order=order,det_mod1009=olddet*minor%P)
    d.setdefault('schur_checks',[]).append(dict(dense_tags=tags,increment=q,prev=olddet,minor=minor,probed=36*len(tags)))
    for k in tags:
        if k not in d['hashes']:d['hashes'][k]=sha256((root/(k+'-out.bin')).read_bytes()).hexdigest()
    d['inputs'][Path(__file__).name]=sha256(Path(__file__).read_bytes()).hexdigest()
    path.write_text(json.dumps(d,separators=(',',':'))+'\n')
    print('rank',len(rr),'minor',d['det_mod1009'],round(monotonic()-t,1),sha256(path.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':add(['B9-basis10-7600-'+s for s in sys.argv[1:]])

