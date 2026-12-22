"""Independent chunked ordered-permutation evaluation of selected three-form coefficients."""
from B9_ten_basis import *
from itertools import islice
def check(seed,label,n,ids):
    g=triple_graphs(n);h,c=spec(seed,label);name=f'B9-basis10-{n}-{seed}'+(f'-L{label}' if label else '')
    V=readraw(name);_,J=rawframe(h,c,'B9-verify10');K,_=hard_basis(J)
    allX=[]
    for i in range(10):
        for j in range(10):
            allX.append([sum(asmod(h[j][u]-h[i][u]*sum(a*b for a,b in zip(J.n[i],h[j])))*asmod(K[3*i+b,s]) for b,u in enumerate(J.non[i]))%P for s in range(26)])
    X=np.asarray(allX,dtype=np.int64).reshape(10,10,26)
    E4=edges(10);E5=list(combinations(range(10),5));d4=dettab(h,4,10);d5=dettab([p+(v,) for p,v in zip(h,c)],5,10)
    trio=list(combinations(range(26),3));sel=[];tot={}
    for r in ids:
        coords=[int(k) for k in np.flatnonzero(V[r])[:3]];assert len(coords)==3
        for k in coords:sel.append((r,k));tot[r,k]=0
    p=permutations(range(10));powers=[np.array([10**j for j in range(k-1,-1,-1)],dtype=np.int32) for k in (4,5)]
    while True:
        z=np.array(list(islice(p,16000)),dtype=np.int32)
        if not len(z):break
        for r in ids:
            _,v,*other=g[r];qu=other[:4];a,b,c,d,e,f=other[4:]
            val=d5[z[:,E5[v]]@powers[1]].astype(np.int64)
            for j in qu:val=(val*d4[z[:,E4[j]]@powers[0]])%P
            for _,k in [v for v in sel if v[0]==r]:
                i,j,l=trio[k]
                x=X[z[:,a],z[:,b]];y=X[z[:,c],z[:,d]];w=X[z[:,e],z[:,f]]
                dt=x[:,i]*(y[:,j]*w[:,l]-y[:,l]*w[:,j])-x[:,j]*(y[:,i]*w[:,l]-y[:,l]*w[:,i])+x[:,l]*(y[:,i]*w[:,j]-y[:,j]*w[:,i])
                tot[r,k]=(tot[r,k]+int((val*(dt%P)).sum()))%P
    assert all(v==int(V[r,k]) for (r,k),v in tot.items())
    print(seed,dict((str(k),v) for k,v in tot.items()),flush=True)
    return [[r,k,v] for (r,k),v in tot.items()]
if __name__=='__main__':
    out=check(53,0,7600,[0,17,171,652]);dest=W/'B9-ten-raw-recheck.json'
    dest.write_text(json.dumps(dict(entries=out,inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),W/'B9TenRaw.cs')}),separators=(',',':'))+'\n')
    print(sha256(dest.read_bytes()).hexdigest())

