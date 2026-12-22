"""Exact on-shell higher-jet probes, stored in factored plane-wave form."""
import numpy as np
import seven_quartic_probe as q
import free_tensor_fixtures as f

def rotate_once(k,T,rng):
    v=np.zeros(11,dtype=np.int64)
    v[rng.choice([0,2,4,6,8,10],2,replace=False)]=1
    v[int(rng.choice([1,3,5,7,9]))]=int(rng.choice([-1,1]))
    w=np.zeros(11,dtype=np.int64);w[0]=1
    L=(np.eye(11,dtype=np.int64)-2*np.outer(v,q.eta*v))@(np.eye(11,dtype=np.int64)-2*np.outer(w,q.eta*w))
    L=q.eta[:,None]*L*q.eta[None,:]
    for axis in range(4):
        T=np.tensordot(L,T,axes=(1,axis));T=np.moveaxis(T,0,axis)
    return L@k,T
def rotate(k,T,rng):
    for step in range(2):k,T=rotate_once(k,T,rng)
    return k,T
def waves(n,rng,kind):
    ks=[];Ts=[]
    for _ in range(n):
        k=np.zeros(11,dtype=np.int64);k[0]=k[1]=1
        if kind=='F':
            vals=np.zeros((1,330),dtype=np.int64)
            for j,I in enumerate(q.fours):
                if I[0] in (0,1) and I[1]>=2:
                    # Both k entries share the same three-form polarization.
                    key=I[1:]
                    if I[0]==0:pass
            A={I:int(rng.integers(-1,2)) for I in q.combinations(range(2,11),3)}
            for j,I in enumerate(q.fours):
                if I[0] in (0,1) and I[1]>=2:vals[0,j]=A[I[1:]]
            T=q.flux(vals)[0]
        else:
            h=np.zeros((11,11),dtype=np.int64);a=rng.integers(-1,2,(9,9));h[2:,2:]=a+a.T
            h[2,2]-=sum(int(q.eta[i]*h[i,i]) for i in range(11))
            T=(np.einsum('a,c,bd->abcd',k,k,h)-np.einsum('b,c,ad->abcd',k,k,h)
               -np.einsum('a,d,bc->abcd',k,k,h)+np.einsum('b,d,ac->abcd',k,k,h))
        k,T=rotate(k,T,rng);ks.append(k);Ts.append(T)
    ks=np.array(ks);Ts=np.array(Ts)
    assert not np.any(np.einsum('Za,Za,a->Z',ks,ks,q.eta))
    assert not np.any(np.einsum('Za,Zabcd,a->Zbcd',ks,Ts,q.eta))
    if kind=='W':f.check_weyl(Ts)
    return ks,Ts
def fixtures(n=14,seed=185099):
    data,info=f.fixtures(n,seed)
    rng=np.random.default_rng(seed+1)
    kf,F2=waves(n,rng,'F');kw,W1=waves(n,rng,'W')
    Dr2,mom=f.plane_drho(n,rng);kr=np.array(mom,dtype=np.int64)
    rho2=[]
    for a,k in zip(Dr2,kr):
        j=int(np.flatnonzero(k)[0]);assert not np.any(a[j]%int(k[j]));rho2.append(a[j]//int(k[j]))
    rho2=np.array(rho2);f.check_rho(rho2)
    DF2=kf[:,:,None,None,None,None]*F2[:,None]
    DDr=6*kw[:,:,None,None,None]*f.wrho(W1)[:,None]+kf[:,:,None,None,None]*f.gradient_rho(DF2)[:,None]
    assert not np.any(f.qweyl(DDr))
    assert not np.any(f.qflux_derivative(DDr))
    data.update({'kf':kf,'F2':F2,'kw':kw,'W1':W1,'kr':kr,
                 'QF2':12*f.qflux(rho2),'QW1':12*f.qweyl(Dr2),'DDr':DDr,
                 'Er':data['Dr_W']+data['Dr_DF']})
    info.update({'higher_seed':seed+1,'F2_momenta':kf.tolist(),'W1_momenta':kw.tolist(),'D2rho_momenta':kr.tolist()})
    return data,info
if __name__=='__main__':
    d,i=fixtures(2);print('PASS factored higher jets')
