"""Integer-monic physical bracket covariants using A's determinant/edge representation."""
from B6_Q_contacts import S,J,X,np
from B6_Q_pole import exterior,smul
from A0010_volumes import fusion_table,chunks
from B6_exact_six import AB,V,mass
def features(L,R):
    li,dl=X.pack(L);rr,dr=X.pack(R);ix=S.model()[1]
    lp=exterior(li[:,None])[:,0];rp=exterior(rr[:,np.array(AB),:])
    vol=sum(s*smul(lp[:,x,None],rp[:,:,y].transpose(0,2,1)) for x,y,s in fusion_table())
    om=X.mm(li.transpose(0,2,1)@V.J.K.J4,li).reshape(J.N,144)
    ma=[mass(L[:,2*i:2*i+2],L[:,2*j:2*j+2]) for i in range(6) for j in range(6)]
    sm=np.array([J.const(v).v for v in ma],dtype=object).T*dl**4
    assert all(int(v)==v for v in sm.flat);sm=np.array([int(v) for v in sm.flat],dtype=object).reshape(sm.shape)
    js=np.array(V.js,dtype=object);v=np.zeros((J.N,len(ix)+1,6),dtype=object)
    for k in 'TCDE':
        fs=[(h,n) for h,(q,n) in enumerate(ix) if q==k]
        for st in range(0,len(fs),32):
            block=fs[st:st+32];inds,ids=zip(*block);out=np.zeros((J.N,len(ids),6),dtype=object)
            for dest,mi,ed,ss in chunks(k,tuple(ids)):
                w=None
                for e in ed:w=om[:,e] if w is None else smul(w,om[:,e])
                q=vol[:,mi]
                if w is not None:q=smul(q,w[:,:,None])
                out[:,dest]+=q*ss[None,:,None]
            arr=2*out
            if k=='T':arr-=((arr@js)//2)[:,:,None]*js
            v[:,list(inds)]=arr
    v[0,-1]=2*dr**2*js
    return sm,v,dl,dr
