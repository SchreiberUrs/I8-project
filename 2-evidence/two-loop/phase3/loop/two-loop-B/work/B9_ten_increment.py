"""Add new spectra by a finite-field Schur complement and record the resulting actual square minor."""
from B9_ten_joint import *
lib.nmod_mat_solve.argtypes=[ptr,ptr,ptr];lib.nmod_mat_solve.restype=C.c_int
def solve(A,B):
    r,w=B.shape;assert A.shape==(r,r)
    with native_mat(A) as ma,native_mat(B) as mb:
        x=(u*32)();lib.nmod_mat_init(x,r,w,P)
        try:
            assert lib.nmod_mat_solve(x,ma,mb)
            v=np.zeros((r,w),np.uint16)
            for i in range(r):v[i]=getrow(x,i,w)
        finally:lib.nmod_mat_clear(x)
    return v
def extend(values):
    path=W/'B9-ten-complete-basis.json';d=json.loads(path.read_bytes());g=triple_graphs(d['count']);t=monotonic()
    fs=d['features'];order=d.get('minor_order',[(tag,j) for tag,z in fs.items() for j in z])
    def columns(keys):
        refs={tag:readraw(tag) for tag in dict(keys)}
        return np.column_stack([refs[tag][:,j] for tag,j in keys])
    A=columns(order);rr=d['rows'];new=[]
    for seed,lab in values:
        tag=f'B9-basis10-7600-{seed}-L{lab}';taken=set(fs.get(tag,[]));rg=Random(50369+seed*43+len(taken))
        avail=sorted(set(range(2600))-taken)
        for j in rg.sample(avail,min(400,len(avail))):new.append((tag,j))
    Z=columns(new);Y=solve(A[rr],Z[rr]);print('interpolated',len(rr),len(new),round(monotonic()-t,1),flush=True)
    B=(Z.astype(np.int32)-multiply(A,Y).astype(np.int32))%P
    assert not B[rr].any()
    er=pickrows(B);q=len(er);ec=sorted(pickrows(B[er].T)) if er else []
    assert len(ec)==q and len(rr)+q<=3653
    dd=detmod(B[np.ix_(er,ec)]) if q else 1
    prev=d['det_mod1009'];rr=rr+er;order=order+[new[i] for i in ec];fs={}
    for tag,j in order:fs.setdefault(tag,[]).append(j)
    # The product is the determinant with precisely the stored row and column order.
    det=prev*dd%P;assert det
    d.update(r=len(rr),rows=rr,graphs=[g[i] for i in rr],features=fs,minor_order=order,det_mod1009=det)
    d.setdefault('schur_checks',[]).append(dict(spectra=values,increment=q,prev=prev,minor=dd,probed=len(new)))
    for tag,j in new:
        if tag not in d['hashes']:d['hashes'][tag]=sha256((root/(tag+'-out.bin')).read_bytes()).hexdigest()
    d['inputs'][Path(__file__).name]=sha256(Path(__file__).read_bytes()).hexdigest()
    path.write_text(json.dumps(d,separators=(',',':'))+'\n')
    print('new rank',len(rr),'increase',q,'minor',det,'seconds',round(monotonic()-t,1),sha256(path.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':extend([tuple(map(int,x.split(','))) for x in sys.argv[1:]])

