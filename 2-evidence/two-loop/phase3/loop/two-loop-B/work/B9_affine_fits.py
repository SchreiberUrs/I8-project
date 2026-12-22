"""Fit the complete calibrated hard and shear equations for a common polynomial upper."""
from B9_affine_origin import *
def map_raw(f,J,L):
    free=sorted(J.vindex,key=J.vindex.get)
    M=f.k[[4*J.raw[i][0]+J.raw[i][1] for i in free]]
    return M.T@L@M%P
def local_diff(f,z):
    o=Origin(f.H,f.c,z);J=o.jet()
    L=np.asarray([[asmod(J.L[i,j]) for j in range(J.L.ncols())] for i in range(J.L.nrows())],dtype=np.int64)
    g=map_raw(f,J,L-o.spin(J));a,b=np.triu_indices(f.n,1)
    return g[a,b]
def main():
    m=int(sys.argv[1]);N=int(sys.argv[2]) if len(sys.argv)>2 else 10
    name={7:'B9-raw-7-300-0',9:'B9-raw-9-2600-0'}[m]
    base=W/(name+'.json');data=json.loads(base.read_bytes());G=data['graphs'];tag=f'B9-affine-fit-{m}-{N}'
    # Independent short-cut pilot on a known positive seed at seven legs, then the calibrated nonet.
    seeds=(data['seeds']+[20083+29*i for i in range(max(0,N-8))])[:N]
    fs=[Frame(m,s) for s in seeds];zs=gradients(m,[f.H for f in fs],tag);gp=save_graphs(G,tag)
    A=[];b=[];start=monotonic();used=[];n=len(G)
    for seed,f,z in zip(seeds,fs,zs):
        try:rhs=local_diff(f,z)
        except ValueError as exc:
            if 'invertible' not in str(exc):raise
            print('chart nonunit',seed,flush=True);continue
        v=f.run(binary(),gp,tag);vh,vs=f.constraints(np.vstack((v,rhs)))
        a=np.hstack((vh,vs));A.append(a[:-1].T);b.extend(a[-1]);used.append(seed)
        aug=nm(np.column_stack((np.vstack(A),b)));r,js=pivot(aug)
        print('fit',m,len(used),len(js),js[-1] if js else None,'out of',n,round(monotonic()-start,1),flush=True)
        if n in js:raise RuntimeError(('inconsistent at',seed))
    free=[i for i in range(n) if i not in js]
    particular=[0]*n
    for j,i in enumerate(js):particular[i]=int(r[j,n])
    V=nm(np.vstack(A));assert V*nm(np.array(particular)[:,None])==nm(np.array(b)[:,None])
    kernel=null(V);assert kernel.shape==(n,len(free))
    doc=dict(m=m,prime=P,used=used,n=n,rank=len(js),free=free,particular=particular,kernel=kernel.T.tolist(),
        inputs={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),base,W/'B9_affine_origin.py',W/'B9AffineScalar.cs')})
    out=W/(tag+'.json');out.write_text(json.dumps(doc,separators=(',',':'))+'\n')
    print('remaining',len(free),sha256(out.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
