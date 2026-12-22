"""Rational common nonet equations aggregated over the 45 partitions of each supplied parent."""
from B9_exact_parent_tools import *
from flint import fmpq_mat
import gzip
def compress_z(A):
    return [[str(x) for x in r] for r in A]
def parent(seed,n,label):
    tag=f'B9-parent-{seed}-{n}-{label}'
    h=geometry(seed);c=[0]*10;c[4+label]=1;c[-1]=-1
    old=np.load(W/(tag+'.npz'));phys=json.loads((W/(tag+'-physical.json')).read_bytes())
    assert phys['h']==[list(z) for z in h] and phys['c']==c
    src=[F(Q(x)) for x in phys['mixed']]
    cases=profiles(h,c,n,3000+seed+13*label);nc=len(cases)
    assert nc==len(src)
    H=[(v+(0,),vec(e,t)) for v,t in zip(h,c)]
    G=json.loads((W/'B9-raw-9-2600-0.json').read_bytes())['graphs'];ng=len(G)
    gp=save_graphs(G,tag+'-exact');start=monotonic()
    # Each stored row is an integer multiple of its rational equation, including the RHS.
    matrix=fmpq_mat(nc,ng);aff=[fmpq(0)]*nc
    kept=[];kmod=np.empty((0,ng),dtype=np.int64)
    for a,b in combinations(range(10),2):
        rest=[i for i in range(10) if i not in (a,b)]
        hh=[tuple(x+y for x,y in zip(h[a],h[b]))]+[h[r] for r in rest]
        cc=[c[a]+c[b]]+[c[r] for r in rest]
        childtag=tag+f'-{a}-{b}';J,L,V,den,C,Y=make_exact(hh,cc,childtag,gp,ng)
        assert len(L)==V.shape[1]==len(Y)
        if (a,b)==(0,1):
            from B9_four_scalar_jet import integer_scalar
            t,g=integer_scalar(tuple(hh));t1,g1,_=square_data(hh,cc,childtag)
            assert t==t1 and [list(row) for row in g]==g1
            J0,L0,Phi=matrices(hh,cc,gradients(9,[hh],tag+'-recheck')[0],childtag+'-recheck',gp,binary())
            assert np.all(V%P*pow(den,-1,P)%P==Phi%P)
            print('exact scalar, gradient and raw coordinates independently checked',flush=True)
        if len(kept)<347:
            Am=C@(V.T%P)%P
            block=np.vstack((kmod,Am));p=pivot(nm(block.T))[1]
            js=[j-len(kmod) for j in p if j>=len(kmod)]
            if js:
                D=C[js]
                if int(np.abs(D).max())*int(np.abs(V).max())*D.shape[1]<2**62:zs=(D@V.T).tolist()
                else:zs=exact_product(D.tolist(),V.T.tolist()).tolist()
                for rr,d in zip(zs,D):
                    rhs=den*sum(int(d[j])*Y[j] for j in np.flatnonzero(d))
                    kept.append([int(x)*int(rhs.denominator) for x in rr]+[int(rhs.numerator)])
                kmod=block[p]
                assert len(kept)<=347
        measure=exact_geometry(J);merged=cache(lambda u,v:bracket(H[a],u,H[b],v))
        rows=[];scales=[];targets=[]
        for i,case in enumerate(cases):
            merge=merged(case[a],case[b])
            if not(any(merge[1]) or any(merge[2])):continue
            base,weights=measure((merge,)+tuple(case[r] for r in rest))
            aff[i]+=base+sum(v*L[j] for j,v in weights.items())
            weights={j:v for j,v in weights.items() if v}
            if weights:
                d=lcm(*[int(v.denominator) for v in weights.values()])
                row=[0]*len(L)
                for j,v in weights.items():row[j]=int(d*v)
                rows.append(row);scales.append(d*den);targets.append(i)
        if rows:
            Qv=exact_product(rows,V.T.tolist())
            for j,(i,d) in enumerate(zip(targets,scales)):
                for k in range(ng):
                    z=Qv[j,k]
                    if z:matrix[i,k]+=fmpq(z,d)
        if b==9 or a+b==1:
            print('pair',a,b,'retained',len(kept),'seconds',round(monotonic()-start,1),flush=True)
    assert np.all(modmat(matrix)==old['matrix'])
    assert np.all(np.array([asmod(x) for x in aff])==old['affine'])
    out=[zrows(row+[10*s-v]) for row,s,v in zip(matrix.tolist(),src,aff)]
    def short(row):
        d=0
        for x in row:d=gcd(d,abs(x))
        return [int(x)//max(d,1) for x in row]
    doc=dict(seed=seed,label=label,n=n,prime=P,hard=[short(r) for r in kept],attachment=[short(r) for r in out],
        physical=[str(s) for s in src],affine=[str(x) for x in aff],basis='B9-raw-9-2600-0.json')
    dst=W/(tag+'-exact.json.gz')
    with gzip.open(dst,'wt',encoding='ascii',compresslevel=4) as f:json.dump(doc,f,separators=(',',':'))
    print('exact rows',dst.name,dst.stat().st_size,sha256(dst.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':parent(*map(int,sys.argv[1:4]))

