"""Recover the polarized u/v insertions from a fixed-plane harmonic table and normalize by color count."""
from fixed_harmonic_planes import *
from collections import Counter
from math import factorial
def interpolate(A,p):
    sh=tuple(i+1 for i in PAT);z=A.reshape(sh+(788,))
    for j,d in enumerate(PAT):
        a=np.moveaxis(z,j,0);out=np.empty_like(a);out[0]=a[0]
        if d==1:out[1]=a[1]-a[0]
        else:
            b=a[2]-2*a[1]+a[0]
            if p:out[2]=b*pow(2,-1,p)%p
            else:
                assert not np.any(b%2);out[2]=b//2
            out[1]=a[1]-a[0]-out[2]
        z=np.moveaxis(out%p if p else out,0,j)
    return z.reshape(A.shape)
def run(n,save):
    st=monotonic();P=1009;F=Family(H);K,C=F.factors(PAT);bs=bases(n);pr=Projection(P);L=[];vs=[];tt=None
    ref=hc.HERE/'two-color-harmonic-integers.npz'
    if ref.exists():
        cache=np.load(ref);cached=np.asarray(cache['table'].astype(str),dtype=object)
        cached=np.array([int(x) for x in cached.flat],dtype=object).reshape(cached.shape)
        if len(cached)<n:cached=None
    else:cached=None
    for i,B in enumerate(bs):
        v,tt=values(F,B);vs.append(v)
        if cached is None:a=interpolate(calc(K,C,v,P),P)
        else:a=np.asarray(cached[i]%P,np.int64)
        L.append(a)
    l=len(tt);A=np.vstack(L);mins=np.tile(np.minimum(tt.sum(axis=1),8-tt.sum(axis=1)),n);b,u=pr.project(A[:,:-1]);m=np.column_stack((b,u,A[:,-1]))
    for d in range(5):
        for mask in (mins==d,mins<=d):
            rows=pivots(m[mask],P)[0];print('two colors',n,'minority',d,'available',sum(mask),'rank',len(rows),'independent',430 in rows,flush=True)
    if not save:return
    if cached is None:
        ex=[]
        for i,v in enumerate(vs):
            bd=int(abs(v).max())**7*int(abs(C[:,2]).sum());M=1;t=np.zeros_like(L[i],dtype=object)
            for p in primes():
                a=calc(K,C,v,p);t+=M*np.asarray((a-np.asarray(t%p,np.int64))*pow(M,-1,p)%p,dtype=object);M*=p
                if M>2*bd:break
            t=np.where(2*t>M,t-M,t);assert int(abs(t).max())<=bd;t=interpolate(t,0);assert np.array_equal(np.asarray(t%P,np.int64),L[i]);ex.append(t);print('exact two-color plane',i,'seconds',round(monotonic()-st,1),flush=True)
        cached=np.stack(ex)
        np.savez_compressed(ref,table=cached.astype('S'))
    A=cached[:n].reshape(-1,788);T=system(A[:,:-1],A[:,-1]);M=np.asarray(T%P,np.int64);n0=len(A);c=pivots(M,P)[0];assert 375 in c
    priority=np.r_[np.arange(n0,len(T)),np.argsort(mins,kind='stable')];r=priority[pivots(M[priority][:,c].T,P)[0]].tolist();Z,R=flint_types();v=R(Z(T[r][:,c].tolist()).transpose()).solve(R(Z([[80*int(j==375)] for j in c])),algorithm='dixon')
    num,de=v.numer_denom();w=[int(num[i,0]) for i in range(len(r))];de=int(de)
    assert all(sum(k*T[i,j] for i,k in zip(r,w))==80*de*int(j==375) for j in range(376))
    z=dict(H=H.tolist(),pattern=PAT,planes=[[u.tolist(),v.tolist()] for u,v in bs],support=[[i//l,tt[i%l].tolist()] for i,k in zip(r,w) if i<n0 and k],numerators=[str(k) for i,k in zip(r,w) if i<n0 and k],auxiliary_rows=[i-n0 for i,k in zip(r,w) if i>=n0 and k],auxiliary_numerators=[str(k) for i,k in zip(r,w) if i>=n0 and k],denominator=str(de),normalization='For each frequency s use k_s copies of plane vector v and m_s-k_s copies of u. Divide its listed weight by the product of k_s! (m_s-k_s)! over all species to use fully polarized ordinary readings.',table_sha256=sha256(ref.read_bytes()).hexdigest(),checked_columns=376,pins={p.name:h for p,h in hc.PINS.items()})
    (hc.HERE/'two-color-harmonic-exact.json').write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print('two-color normalized',len(z['support']),'minority histogram',dict(Counter(int(mins[i]) for i,k in zip(r,w) if i<n0 and k)),'denom digits',len(str(de)),'seconds',round(monotonic()-st,1),flush=True)
if __name__=='__main__':run(int(sys.argv[1]),'--save' in sys.argv)

