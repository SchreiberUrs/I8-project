"""Full homogeneous six-wave tensors on rectangular jets, with sparse Bose contractions."""
from B6_allsextic import *
from functools import cache
from A0010_modstate import batched,const_gemm,coeffpair
from A0010_thin import odd_basis,weight4
def axforms(L,R):
    _,ids=model();groups={k:[n for t,n in ids if k==t] for k in 'TCDE'}
    pp={k:np.array(v,dtype=np.int64) for k,v in groups.items()}
    massv=[mass(L[:,2*i:2*i+2],L[:,2*j:2*j+2]) for i in range(6) for j in range(6)]
    s=F.pack(np.array(massv,dtype=object))
    jj=np.zeros((6,6),np.int64);jj[:4,:4]=V.J.K.J4
    I=V.C.u6;arr={k:[] for k in pp}
    for ab in AB:
        Z=F.pack(np.vstack((L,R[list(ab)])))
        x=Z[:,:,::2].transpose(0,2,1);y=Z[:,:,1::2].transpose(0,2,1)
        B=(F.mul(x[:,:,:,None],y[:,:,None,:])-F.mul(y[:,:,:,None],x[:,:,None,:]))%P
        a=B[:,:,I[0],I[1]]
        H=(a@V.C.hp.reshape(15,-1)%P).reshape(F.N,6,15,15)
        vh=batched(a[:,None],H).reshape(F.N,36,15)
        z=batched((B@jj%P)[:,:,None],B[:,None,:])
        v2=((z+z.swapaxes(1,2))%P)[:,:,:,I[0],I[1]].reshape(F.N,36,15)
        zz=batched((z@jj%P)[:,:,:,None],B[:,None,None,:])
        v3=((zz+zz.transpose(0,3,2,1,4,5))%P)[:,:,:,:,I[0],I[1]].reshape(F.N,216,15)
        for k,w in [('T',a),('C',v2),('D',v3)]:
            arr[k].append(F.mm(vh,w.transpose(0,2,1)).reshape(F.N,-1)[:,pp[k]])
        e=batched(batched(v2[:,None],H),v2[:,None].transpose(0,1,3,2))
        arr['E'].append(e.reshape(F.N,-1)[:,pp['E']])
    a={k:np.stack(v,axis=-1) for k,v in arr.items()}
    js=np.array(V.js,dtype=np.int64)
    a['T']=(a['T']-(a['T']@js%P)[:,:,None]*js*pow(2,-1,P))%P
    ids0={v:i for i,v in enumerate(ids)};vec=np.zeros((F.N,len(ids)+1,6),np.int64)
    for k,values in a.items():vec[:,[ids0[k,i] for i in groups[k]]]=values
    vec[0,-1]=js%P
    return s,vec
@cache
def plan():
    ds,ids=model();idx={u:i for i,u in enumerate(ids)};tau=len(ids)
    base={};ss=set();out={}
    for bd,ts in ds.items():
        b,d=bd
        if not d:
            for s,vs,c in ts:ss.add(s)
            out[bd]=[(s,c) for s,v,c in ts]
            continue
        terms=[]
        for s,vs,c in ts:
            ss.add(s)
            if b==1:u,v=[tuple(idx[x] for x in p) for p in vs]
            else:
                vv=[idx[q] for q in vs]+[tau]*(4-d);u,v=tuple(vv[:2]),tuple(vv[2:])
            # Attach mass factors to a pair in a deterministic order. A scalar
            # attached to the trace pair has the same common jet algebra.
            l=(s,u);r=v
            terms.append((l,r,c))
        ls=sorted({l for l,r,c in terms});rs=sorted({r for l,r,c in terms})
        lidx={x:i for i,x in enumerate(ls)};ridx={x:i for i,x in enumerate(rs)}
        acts=[]
        for col in range(8):
            active=sorted((lidx[l],ridx[r],int(c[col])) for l,r,c in terms if c[col])
            if not active:acts.append(None);continue
            left,right,cf=np.array(active,dtype=np.int64).T
            uq,at=np.unique(left,return_index=True);acts.append((uq,at,right,cf))
        out[bd]=(ls,rs,acts);base.setdefault(b,set()).update([u for s,u in ls]+rs)
    feats={b:sorted(v) for b,v in base.items()};return out,feats,ss
def tensor(s,features):
    cases,ps,ss=plan()
    @cache
    def mono(k):
        if not k:return F.unit
        if len(k)==1:return s[:,k[0]]
        cut=len(k)//2;return F.mul(mono(k[:cut]),mono(k[cut:]))
    out=[np.zeros((F.N,8,d),np.int64) for d in (1,100,441)]
    central=np.zeros((F.N,8,126),np.int64);odd=np.zeros((F.N,8,35),np.int64)
    m0,_,m4=operators();m1,w1=weight4();pieces={}
    for b,pairs0 in ps.items():
        batches=[];a,c=odd_basis()[0].T;mat1=odd_basis()[1]
        for q in np.array_split(np.asarray(pairs0),max(1,(len(pairs0)+63)//64)):
            u,v=[features[:,x] for x in q.T]
            if b==2:bs=coeffpair(u,v)
            else:bs=const_gemm((F.mul(u[:,:,a],v[:,:,c])-F.mul(u[:,:,c],v[:,:,a]))%P,mat1)
            batches.append(bs)
        pieces[b]=(np.concatenate(batches,axis=1),{x:i for i,x in enumerate(pairs0)})
    for (b,d),record in cases.items():
        if not d:
            weights=np.stack([mono(q) for q,c in record],axis=1);cs=np.array([c for q,c in record])
            zz=(weights@cs)%P
            if b==0:out[0][:,:,0]=-zz%P
            else:central=(central+zz[:,:,None]*m0)%P
            continue
        ls,rs,acts=record;pool,ii=pieces[b];den=pool.shape[-1]
        right=pool[:,[ii[q] for q in rs]]
        # Process bounded blocks of left pair atoms to avoid a dense tensor on
        # the full Bose orbit, and avoid forming a large sparse matrix as dense.
        for col,act in enumerate(acts):
            if act is None:continue
            uq,at,ri,cf=act;ends=np.r_[at[1:],len(ri)]
            G=np.zeros((F.N,den,den),np.int64)
            for h in range(0,len(uq),96):
                stop=min(h+96,len(uq));lo=at[h];hi=ends[stop-1]
                keys=[ls[i] for i in uq[h:stop]]
                lp=pool[:,[ii[q] for m,q in keys]]
                if any(m for m,q in keys):lp=F.mul(lp,np.stack([mono(m) for m,q in keys],axis=1)[:,:,None])
                rr=np.add.reduceat(right[:,ri[lo:hi]]*cf[None,lo:hi,None],at[h:stop]-lo,axis=1)%P
                G=(G+F.mm(lp.transpose(0,2,1),rr))%P
            dest=central[:,col] if b==2 else odd[:,col];lookup=mats if b==2 else m1
            for j in range(den):np.add.at(dest,(slice(None),lookup[j]),G[:,j])
    out[1]=-const_gemm(odd%P,w1)%P;out[2]=-const_gemm(central%P,m4)%P
    return out
def evaluate(L,R):return tensor(*axforms(L,R))
if __name__=='__main__':
    from A0010_sew import M
    from A0010_modfast import fast
    from A0010_thin import make,mix
    F.setring((0,));l,t=M.m.frame(6,137);G=M.hard(l,t)
    z=evaluate(G[:4],G[4:]);f=covariants(G[:4],G[4:]);h=make(f);c=fast(f)
    assert np.array_equal(z[2][:,:2],c)
    for k in range(3):assert np.array_equal((np.array(mix)@z[k][0]%P),h[k][0]),k
    print('all coefficient controls',[(v.shape,int(v.sum()%P)) for v in z])

