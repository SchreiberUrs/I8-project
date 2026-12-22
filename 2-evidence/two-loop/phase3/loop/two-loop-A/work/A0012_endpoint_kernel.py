"""Metric derivative of the rigid 3-form source sewn to the graviton--form stress vertex.
The metric line has no background insertion. All denominators are kept in the
simple gauges, with the marked initial C propagator canceled only in its numerator.
As in the split pilot, common scalar vertex units and powers of 81 are stripped.
"""
from A0012_physical_kernels import *
from itertools import combinations_with_replacement
dual=G['dual']
@cache
def action(n,a,b):
    # Infinitesimal exterior action of e_a tensor e_b-flat.
    ms=M3 if n==3 else M4;ix=IX3 if n==3 else IX4
    d=dual(b);ii=[];jj=[];vv=[]
    for j,m in enumerate(ms):
        if not m&(1<<d):continue
        t=m^(1<<d)
        if t&(1<<a):continue
        ii.append(ix[t|(1<<a)]);jj.append(j)
        vv.append((-1)**((m%(1<<d)).bit_count()+(t%(1<<a)).bit_count()))
    return csr(ii,jj,vv,(len(ms),len(ms)))
@cache
def c4metric():
    ii=[];vv=[]
    for ids in C4:
        ds=tuple(dual(i) for i in ids)
        ii.append(IX4[mask(ds)]);vv.append((-1)**sum(a>b for j,a in enumerate(ds) for b in ds[j+1:]))
    return csr(ii,np.arange(330),vv,(330,330))
@cache
def generator(a,b):
    # d_H gamma*gamma on C leaves the one ψ vector index fixed.
    V=csr([a],[dual(b)],[1],(11,11))
    return action(3,a,b)@mark()-mark()@kron(V,eye(32,dtype=np.int64),format='csr')
@cache
def channels():
    I=eye(330,dtype=np.int64,format='csr')
    out=[]
    for a,b in combinations_with_replacement(range(11),2):
        L=generator(a,b)+generator(b,a)
        # Contract the two symmetric derivatives with the unnormalized de
        # Donder numerator. tr(Lambda4 U)=4 on the 4-form representation;
        # the stress trace 8-11=-3 reduces the metric trace coefficient.
        u,v=dual(a),dual(b)
        R=c4metric()@(9*(action(4,u,v)+action(4,v,u))-(6*int(u==dual(v)))*I)
        if L.nnz and R.nnz:out.append((mod(L),mod(R),1 if a==b else 2))
    return out
@cache
def static_fields(row,ori,axis):
    hs,pol,ferm,fac=inputs(row,ori,axis)
    return [pauli_mixed(pol[i]) if i in ferm else pauli(exterior(vec(hs[i]),pol[i])) for i in range(10)]
def chain(path,k,spin,row,ori,axis,marked):
    hs,pol,ferm,_=inputs(row,ori,axis);stat=static_fields(row,ori,axis);C=free()[0]
    M=eye(165,format='csr',dtype=np.int64) if marked else (N(k) if spin else C)
    for i in path:
        knew=add(k,hs[i])
        if i in ferm:
            kC=scale(-1,knew) if spin else k
            H=mm(dC(kC).T,stat[i]);H=H if spin else H.T;spin=not spin
        else:H=stat[i] if spin else CS(pol[i],k,hs[i])
        M=mm(N(knew) if spin else C,mm(H,M));k=knew
    assert not spin
    return k,M
def endpoint(paths,loop,row=0,orientation=0,axis=0):
    p,q=loop;r=scale(-1,add(p,q));start=perf_counter()
    a,M=chain(paths[0],p,False,row,orientation,axis,True)
    b,W=chain(paths[1],r,True,row,orientation,axis,False)
    assert add(a,q,b)==(0,)*11
    A=mm(dC(a),M);B=mm(dC(b),W);path_time=perf_counter()-start
    start=perf_counter();total=0
    for L,R,weight in channels():
        # An endpoint contraction uses the sparsity of both constant tensors.
        Z=mm(A.T,mm(R,B));total=(total+weight*int(Z.multiply(L).sum()))%P
    return total,path_time,perf_counter()-start
if __name__=='__main__':
    from random import Random
    rng=Random(11701);p,q=[tuple(rng.randrange(-2,3) for _ in range(11)) for _ in range(2)]
    paths=((1,0,4,2,5),(3,6,8,7,9))
    t=perf_counter();z=endpoint(paths,(p,q));cold=perf_counter()-t
    second=endpoint(paths,(p,q));assert z[0]==second[0] and z[0]
    # Metric trace consistency on both source tensors.
    S=sum(generator(i,dual(i)) for i in range(11))-2*mark()
    assert not S.nnz
    S=sum(action(4,i,dual(i)) for i in range(11))-4*eye(330,dtype=np.int64,format='csr')
    assert not S.nnz
    print(json.dumps(dict(paths=paths,k=p,l=q,value_mod65537=int(z[0]),cold_seconds=cold,
      warm_paths=second[1],warm_endpoints=second[2],sym_channels=len(channels())),indent=2))

