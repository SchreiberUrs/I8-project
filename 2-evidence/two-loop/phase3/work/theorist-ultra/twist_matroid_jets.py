"""Test the released classical separation on the matroid zero locus of the twisted theta."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
from clebsch_jet_probe import np, hc, inds, lookup, cuts, dense, pairs, dual, sgn, source_graphs
from clebsch_upper_projection import gz, pf, pivots
from clebsch_fourier_exact import system, flint_types
from shear_dag import evaluate
from lagrangian_exact_detector import primes
from hashlib import sha256
from math import comb
from time import monotonic
import sys, json

def fields(n, start, dimension):
    # For dimension r use 2r+1 special factors, with all their momenta in the r-plane.
    # Encode whichever multiplicity is smaller by the coefficient of t.
    marked_special = dimension == 1
    num_marked = 2*dimension+1 if marked_special else 7-2*dimension
    spaces = (4, dimension) if marked_special else (dimension, 4)
    rng = np.random.default_rng(812123 + start*137 + dimension*2077)
    jets = []
    for dim in spaces:
        pot = {I:rng.integers(-1,2,(n,4),dtype=np.int64)
               for d in range(1,8) for I in inds(d) if I[-1]<dim}
        jets.append(pot)
    out = []
    for d in range(7):
        z = np.zeros((num_marked+1,n,len(inds(d)),6),np.int64)
        for k,I in enumerate(inds(d)):
            for g,(dim,pot) in enumerate(zip(spaces,jets)):
                if I and I[-1]>=dim:
                    continue
                for j,(a,b) in enumerate(pairs):
                    if a<dim:
                        z[g,:,k,dual[j]] += sgn[j]*pot[tuple(sorted(I+(a,)))][:,b]
                    if b<dim:
                        z[g,:,k,dual[j]] -= sgn[j]*pot[tuple(sorted(I+(b,)))][:,a]
        out.append(z)
    return out

def table(D,p):
    root={}
    for d in range(2,7):
        e=np.zeros((len(D[0]),D[0].shape[1],len(inds(d))),np.int64)
        for j,I in enumerate(inds(d)):
            for X,Y,m in cuts(I):
                if not X or not Y:continue
                a=D[len(X)][:,:,lookup(len(X))[X]]
                b=D[len(Y)][:,:,lookup(len(Y))[Y]]
                for k in (0,1):
                    for l in (0,1):
                        if k+l<len(e):
                            e[k+l,:,j]+=m*(a[k]*b[l][:,dual]*sgn).sum(axis=1)
        assert not np.any(e%2)
        root[d]=np.stack([dense(v//2%p,d) for v in e]).astype(float)
    a,y=evaluate([v%p for v in D],p,proper_roots=root)
    return np.column_stack((a[-1],y[-1]))

def collect(n,dim,p):
    return np.vstack([table(fields(min(10,n-start),start,dim),p) for start in range(0,n,10)])

def run(n,dims,save):
    st=monotonic();p=1009; tabs=[]
    for d in dims:
        x=collect(n,d,p)
        star=np.array([pf(s,p) for s in gz("local-data")["particular"]],np.int64)
        assert np.array_equal(80*(x[:,:-1]@star%p)%p,x[:,-1])
        tabs.append(x)
        a=np.vstack(tabs)
        from clebsch_upper_projection import Projection
        b,u=Projection(p).project(a[:,:-1]); c=pivots(np.column_stack((b,u,a[:,-1])),p)[0]
        print("dim",d,"samples",len(a),"reduced rank",len(c),"source separates",430 in c,"nonzero raw",int(np.count_nonzero(x[:,-1])),"seconds",round(monotonic()-st,2),flush=True)
    if not save:return
    target=hc.HERE/("twist-matroid-"+''.join(map(str,dims))+"-"+str(n))
    ex=np.zeros(a.shape,dtype=object);M=1;used=[]
    # Each coefficient has 8 bivectors (components <=2), at most C(8,3) slot choices,
    # 4^12 internal indices, <= 2^6 Leibniz allocations, six root components and the sewn weights.
    bd=comb(8,3)*2**8*4**12*2**6*6*max(1,sum(map(abs,source_graphs()[1])))
    for q in primes():
        x=np.vstack([collect(n,d,q) for d in dims])
        ex+=M*np.asarray((x-np.asarray(ex%q,np.int64))*pow(M,-1,q)%q,dtype=object)
        M*=q;used.append(q)
        print("CRT",q,round(monotonic()-st,2),flush=True)
        if M>2*bd:break
    ex=np.where(2*ex>M,ex-M,ex)
    assert int(abs(ex).max())<=bd and np.array_equal(np.asarray(ex%p,np.int64),a)
    T=system(ex[:,:-1],ex[:,-1]);m=np.asarray(T%p,np.int64)
    c=pivots(m,p)[0];priority=np.r_[np.arange(len(a),len(T)),np.arange(len(a))]
    r=priority[pivots(m[priority][:,c].T,p)[0]].tolist();Z,F=flint_types()
    adds=375 in c;minor=F(Z(T[r][:,c].tolist()))
    if adds:v=minor.transpose().solve(F(Z([[80*int(j==375)] for j in c])),algorithm="dixon")
    else:v=minor.solve(F(Z([[int(T[i,-1])] for i in r])),algorithm="dixon")
    u,de=v.numer_denom();de=int(de);w=[int(u[i,0]) for i in range(len(r))]
    if adds:assert all(sum(k*T[i,j] for k,i in zip(w,r))==80*de*int(j==375) for j in range(376))
    else:assert all(sum(k*row[j] for k,j in zip(w,c))==de*row[-1] for row in T)
    receipt=dict(dimensions=dims,rows_per_dimension=n,source_separates=adds,columns=c,rows=r,
        numerators=list(map(str,w)),denominator=str(de),CRT_primes=used,coefficient_bound=str(bd),
        all_columns_checked=376,pins={f.name:h for f,h in hc.PINS.items()},
        sewn_pin=__import__("clebsch_jet_probe").SEWN_HASH,
        implementation_sha256=sha256(hc.Path(__file__).read_bytes()).hexdigest())
    target.with_suffix(".json").write_text(json.dumps(receipt,indent=2)+"\n",encoding="ascii")
    print("verified exact comparison",len(c),"nonzero measurements",sum(i<len(a) and k!=0 for i,k in zip(r,w)) if adds else None,"seconds",round(monotonic()-st,2),flush=True)
if __name__=="__main__":
    run(int(sys.argv[1]),[int(x) for x in sys.argv[2]],"--save" in sys.argv)

