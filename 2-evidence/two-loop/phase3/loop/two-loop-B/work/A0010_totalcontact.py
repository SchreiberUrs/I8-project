"""All eight homogeneous sextics and the polynomial part of GX.
Pair the full Bose orbit with the transposed detector before forming the
eight lower columns. The single requested Taylor coefficient is a dot
product against the reversed final factor."""
from A0010_dualblocks import *
from A0010_volumes import volume,cov
from A0010_boseplan import plan
from A0010_thin import odd_basis
from A0010_modstate import pa,pb,off
from A0010_sew import M
from collections import defaultdict

def features(L,R):
    atoms,_=plan();v,om=volume(L,R);out={}
    for k in 'TCDE':
        ids=atoms[k];parts=[]
        for chunk in np.array_split(np.asarray(ids),max(1,(len(ids)+39)//40)):
            parts.append(cov(k,chunk,v,om))
        forms=np.concatenate(parts,axis=1)
        if k=='T':
            js=np.array(V.js)
            forms=(forms-((forms@js)%P)[:,:,None]*js*pow(2,-1,P))%P
        for t,i in enumerate(ids):out[k,i]=forms[:,t]
    out['tau',0]=F.unit[:,None]*np.array(V.js,dtype=np.int64)[None,:]%P
    oms={}
    for g in atoms['s']:
        x,y=divmod(g,6);oms[g]=F.const(mass(L[:,2*x:2*x+2],L[:,2*y:2*y+2])).v
    return out,oms

@cache
def compile_orbit(num):
    b,idx,c,terms=plan()[1][num];a=sorted({x for x,y in terms});z=sorted({y for x,y in terms})
    aa={x:i for i,x in enumerate(a)};bb={x:i for i,x in enumerate(z)}
    ii,jj,cc=np.array([(aa[x],bb[y],v) for (x,y),v in terms.items()],dtype=np.int64).T
    return a,z,ii,jj,cc
def scalars(oms):
    sc={():F.unit}
    def get(w):
        if w not in sc:sc[w]=oms[w[0]] if len(w)==1 else F.mul(get(w[:-1]),oms[w[-1]])
        return sc[w]
    return get
def side(b,items,forms,sc):
    # Limit transient memory on six-wave cubic Bose orbits.
    dim=(1,10,21)[b];out=np.zeros((F.N,len(items),dim),dtype=np.int64)
    for start in range(0,len(items),48):
        ls=items[start:start+48];ss=np.stack([sc(v) for v,p in ls],axis=1)
        if b==0:out[:,start:start+len(ls),0]=ss;continue
        keep=np.flatnonzero(np.any(ss,axis=0))
        if not len(keep):continue
        u,v=[np.stack([forms[ls[h][1][t]] for h in keep],axis=1) for t in (0,1)]
        if b==2:q=(F.mul(u[:,:,pa],v[:,:,pb])+F.mul(u[:,:,pb],v[:,:,pa])*off)%P
        else:
            ix,A=odd_basis();a,c=ix.T
            q=const_gemm((F.mul(u[:,:,a],v[:,:,c])-F.mul(u[:,:,c],v[:,:,a]))%P,A)
        out[:,start+keep]=F.mul(q,ss[:,keep,None])
    return out
def lastdot(X,Y,u,v):
    z=np.empty(len(u),np.int64)
    for h in range(0,len(u),48):
        ix=slice(h,h+48)
        z[ix]=np.einsum('ij,ij->i',X[u[ix]],Y[v[ix]],optimize=False)%P
    return z
@cache
def degrees(shape):
    mask=np.array(list(__import__('itertools').product((0,1),repeat=len(shape)))[1:],dtype=np.int64)
    points=np.array(list(__import__('itertools').product(*(range(t+1) for t in shape))),dtype=np.int64)
    return mask,points@mask.T
def valuations(x,deg):
    present=np.any(x!=0,axis=2)
    return np.stack([np.min(np.where(present,w[:,None],100),axis=0) for w in deg.T],axis=1)
def oneorbit(b,num,forms,sc,tests):
    aa,bb,ii,jj,sg=compile_orbit(num)
    a=side(b,aa,forms,sc);bmat=side(b,bb,forms,sc)
    use=np.any(a,axis=(0,2))[ii]&np.any(bmat,axis=(0,2))[jj]
    if not np.any(use):return [0]*len(tests)
    mask,deg=degrees(F.shape_);av=valuations(a,deg);bv=valuations(bmat,deg);ans=[]
    lookup={h:t for t,h in enumerate(F.coords)}
    for k,qs in tests:
        U=qs[b];ends=F.dots[lookup[k]]
        # Ignore every exact zero on either side of the final dot product.
        present=np.any(U!=0,axis=(1,2))
        if not np.any(present[ends[0]]):ans.append(0);continue
        cap=mask@k-np.min(deg[present],axis=0)
        active=use&np.all(av[ii]+bv[jj]<=cap,axis=1)
        if not np.any(active):ans.append(0);continue
        u,ui=np.unique(ii[active],return_inverse=True);v,vi=np.unique(jj[active],return_inverse=True)
        x=a[:,u];y=bmat[:,v]
        t=F.mm(x,U);wx=t[ends[0]].transpose(1,0,2).reshape(len(u),-1)
        wy=y[ends[1]].transpose(1,0,2).reshape(len(v),-1)
        vals=lastdot(wx,wy,ui,vi);ans.append(int(vals@sg[active]%P))
    return ans
def allcols(L,R,tests):
    forms,oms=features(L,R);sc=scalars(oms);_,orbits=plan()
    z=np.zeros((len(tests),9),dtype=np.int64)
    for n,(b,idx,cc,table) in enumerate(orbits):
        if not any(np.any(qs[b]) for k,qs in tests):continue
        coeff=np.array(oneorbit(b,n,forms,sc,tests))[:,None];z=(z+coeff*np.array(cc))%P
    return z
def cert():
    from A0010_thin import make,mix,weight4
    F.setring((0,));l,t=M.m.frame(6,137);G=M.hard(l,t);L,R=G[:4],G[4:]
    v=covariants(L,R);H=make(v);h0=actual(v)
    rng=np.random.default_rng(7500);W=[rng.integers(1,P,(1,n)) for n in [1,100,441]]
    a4,M4=weight4();_,_,M6=operators()
    Q0=[W[0][:,:,None],const_gemm(W[1],M4.T)[:,a4],const_gemm(W[2],M6.T)[:,mats]]
    z=allcols(L,R,[((0,),Q0)])[0];got=[*(z[1:3]),*((np.array(mix)@z[1:])%P)]
    expect=[*((h0[0]@W[2][0])%P),*(sum(a[0]@b[0] for a,b in zip(H,W))%P)]
    assert got==expect,(got,expect)
    return dict(seed=137,all_polynomial_columns=z.tolist(),independent_columns=list(map(int,expect)))
if __name__=='__main__':print(json.dumps(cert(),indent=2))

