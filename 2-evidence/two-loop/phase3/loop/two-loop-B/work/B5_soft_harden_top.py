"""A hardened top graviton at the free zero-momentum line, tested in the canonical hard row."""
from B5_soft_four_grav import *
from B5_soft_tate_rational import lift
from itertools import combinations
def invariants():
    hi=extops(4);lo=leg('large',2,7);ws=hi[2][:,None,None]+lo.weights[None,:,None]+lo.weights[None,None,:]
    ids=np.flatnonzero(np.all(ws==0,axis=-1));shape=ws.shape[:3];rows=[]
    for o in (0,1,2):
        ds=np.flatnonzero(np.all(ws==roots[o],axis=-1));M=np.zeros((len(ds),len(ids)),np.int64)
        rr0={j:r for r,j in enumerate(ds)}
        for j,pos in enumerate(np.column_stack(np.unravel_index(ids,shape))):
            for h,A in enumerate([hi[0][o],lo.A[o],lo.A[o]]):
                for y in np.flatnonzero(A[:,pos[h]]):
                    v=pos.copy();v[h]=y;M[rr0[np.ravel_multi_index(v,shape)],j]+=A[y,pos[h]]
        rows.append(M)
    X=nspace(np.vstack(rows));assert X.shape[1]==3
    Z=np.zeros((int(np.prod(shape)),3),np.int64);Z[ids]=X
    return Z.reshape(*shape,3)
def contract(d,s):
    return sum(int(z)*(extops(d-1)[1][i]@extops(d)[1][j]) for z,(i,j) in zip(O[s],combinations(range(8),2)) if z)
def read(X,j):
    # coefficient of top hard word after qtop: remaining q's act on the two soft factors.
    out={}
    for i,mask in enumerate(masks(8,j)):
        vecs={(2,2):X[i]};chosen=[k for k in range(8) if mask>>k&1]
        # Moving the hard complement and soft words past one another and past
        # the initial hard monomial leaves one common sign for fixed j.
        for k in chosen:
            vs={}
            for (a,b),y in vecs.items():
                if a:
                    z=np.tensordot(extops(a)[1][k],y,axes=(1,0))
                    key=(a-1,b);vs[key]=vs.get(key,0)+z
                if b:
                    z=(-1)**a*np.tensordot(extops(b)[1][k],y,axes=(1,1)).transpose(1,0,2)
                    key=(a,b-1);vs[key]=vs.get(key,0)+z
            vecs=vs
        for key,v in vecs.items():out[key]=(out.get(key,0)+v)%P
    return np.vstack([v.reshape(-1,X.shape[-1]) for v in out.values()])%P
def main():
    z=invariants();C=leg('large',2,7).C
    X=np.einsum('ia,jb,habc->hijc',C,C,z,optimize=True)%P
    t=read(X,4);a=[];b=[]
    for i in range(7):
        L=np.tensordot(contract(4,i),X,axes=1)%P
        a.append(read(L,2))
        for j in range(i,7):
            H=np.tensordot(contract(2,j),L,axes=1)%P;b.append(read(H,0))
    m1=np.vstack(a);m2=np.vstack(b);v=np.vstack((m1,m2));_,cc,rs=rr(v,P)
    ker=nspace(v)
    print('input dim',len(z.T),'target',t.tolist(),'linear/quadratic/both ranks',len(rr(m1,P)[1]),len(rr(m2,P)[1]),len(cc),'surviving constant images',(t@ker%P).tolist(),flush=True)
    print('joint minor',rs,cc,int(nmod_mat(v[np.ix_(rs,cc)].tolist(),P).det()))
if __name__=='__main__':main()

