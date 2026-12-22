"""Find additional explicit Taylor functionals that detect every regular formal one-origin hook."""
from B6_one_origin_complete import W, json, np, sha256, raw_int, Hook, Path
from B5_soft_tate_weights import nmod_mat
P=1009

def table(f,ws,seed,degree,aux=None):
    rng=np.random.default_rng(130023+seed)
    z=np.zeros((4,6),np.int64);v=np.zeros_like(z)
    z[:2,:3]=[[3,0,-3],[0,3,-3]]
    for i in range(4):
        a=rng.integers(-3,4,3) if i<2 or aux is None else np.asarray(aux[i-2]);target=v if i<2 else z
        target[i,:3]=-sum(a);target[i,3:]=3*a
    zero,plus,minus=(raw_int(f,t) for t in (z,z+v,z-v))
    factors=[]
    for a,b,c in zip(zero,plus,minus):
        assert not np.any((b-c)%2)
        factors.append([a%P,((b-c)//2)%P,((b+c)//2-a)%P])
    inds=np.array([w[0] for w in ws]).T
    ids=[(2,[w[2] for w in ws]),(1,[w[1] for w in ws]),*[(0,x) for x in inds]]
    c=np.zeros((degree+1,len(ws),len(f.sg)),np.int64);c[0]=f.sg
    for k,ix in ids:
        b=np.zeros_like(c)
        for h,t in enumerate(factors[k]):
            if h<=degree:b[h:]+=c[:degree+1-h]*t[ix]
        c=b%P
    return c.sum(axis=2)%P

def run():
    paths=[W/'B5-one-soft-hook.json',W/'B6-one-origin-exact-orders.json',W/'B6-one-origin-complete.json']
    rec=json.loads(paths[1].read_bytes());ws=json.loads(paths[0].read_bytes())['words'];f=Hook(6)
    ker=np.array([[int(x)%P for x in q] for q in rec['kernel']],np.int64).T
    minimal=[[int(x)%P for x in q] for q in rec['on_kernel']]
    rows=[];picked=[];tests=[]
    def insert(row):
        if nmod_mat([*rows,row],P).rank()>len(rows):rows.append(row);return True
        return False
    for i,row in enumerate(minimal):
        if insert(row):picked.append(i)
    assert len(rows)==4
    cache={}
    for degree in range(7,15):
        for s in range(24):
            if s not in cache:cache[s]=table(f,ws,s,14)@ker%P
            mat=cache[s];assert not np.any(mat[:6])
            assert nmod_mat([*minimal,mat[6].tolist()],P).rank()==4
            row=mat[degree].tolist()
            if insert(row):tests.append(dict(seed=s,degree=degree,row=row))
            if len(rows)==7:break
        if len(rows)==7:break
    assert len(rows)==7
    out=dict(inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in [*paths,Path(__file__)]},prime=P,chosen_minimal=picked,additional=tests,minor_rows=rows,determinant=int(nmod_mat(rows,P).det()))
    assert out['determinant']
    (W/'B6-one-origin-higher.json').write_text(json.dumps(out,indent=1)+'\n')
    print(tests,out['determinant'],flush=True)
if __name__=='__main__':run()


