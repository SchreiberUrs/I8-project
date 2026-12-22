"""Complete polarization tensors on individual fixed rational two-planes at one six-frequency tuple."""
from fixed_harmonic_species import Family,calc,np,hc,Projection,pivots,system,flint_types,det
from lagrangian_exact_detector import primes
from itertools import product,combinations
from math import prod
from time import monotonic
from hashlib import sha256
import json,sys
PAT=(2,2,1,1,1,1);H=np.vstack((np.eye(4,dtype=np.int64),[1,2,3,4],[2,4,6,8]))
def bases(n):
    rng=np.random.default_rng(53917);out=[]
    while len(out)<n:
        u,v=rng.integers(-2,3,(2,4))
        if any(not any(det(h,u,v,e) for e in np.eye(4,dtype=np.int64)) for h in H):continue
        out.append((u,v))
    return out
def values(F,B):
    u,v=B;ts=np.array(list(product(*(range(k+1) for k in PAT))),np.int64);a=u[None,None,:]+ts[:,:,None]*v[None,None,:];cols=[]
    for i,j in F.labels:
        if isinstance(j,tuple):cols.append(a[:,i]@j)
        else:cols.append((ts[:,j]-ts[:,i])*det(H[i],u,H[j],v))
    return np.stack(cols,axis=1),ts
def run(n,save):
    st=monotonic();P=1009;F=Family(H);K,C=F.factors(PAT);pr=Projection(P);V=[];Ls=[];Ms=[];bs=bases(n)
    for k,B in enumerate(bs):
        v,ts=values(F,B);a=calc(K,C,v,P);b,u=pr.project(a[:,:-1]);m=np.column_stack((b,u,a[:,-1]));V.append(v);Ls.append(a);Ms.append(m);x=pivots(m,P)[0];y=pivots(np.vstack(Ms),P)[0]
        print('fixed harmonic plane',k,'raw',len(pivots(a[:,:-1],P)[0]),'alone',len(x),430 in x,'joined',len(y),430 in y,'elapsed',round(monotonic()-st,1),flush=True)
        if 430 in y:break
    if not save or 430 not in y:return
    ex=[]
    for v,a in zip(V,Ls):
        bound=int(abs(v).max())**7*int(abs(C[:,2]).sum());M=1;t=np.zeros_like(a,dtype=object)
        for p in primes():
            ap=calc(K,C,v,p);t+=M*np.asarray((ap-np.asarray(t%p,np.int64))*pow(M,-1,p)%p,dtype=object);M*=p
            if M>2*bound:break
        t=np.where(2*t>M,t-M,t);assert np.array_equal(np.asarray(t%P,np.int64),a);ex.append(t)
    A=np.vstack(ex);T=system(A[:,:-1],A[:,-1]);M=np.asarray(T%P,np.int64);c=pivots(M,P)[0];n0=len(A)
    priority=np.r_[np.arange(n0,len(T)),np.arange(n0)]
    r=priority[pivots(M[priority][:,c].T,P)[0]].tolist();Z,R=flint_types();q=R(Z(T[r][:,c].tolist()).transpose()).solve(R(Z([[80*int(j==375)] for j in c])),algorithm='dixon')
    num,de=q.numer_denom();ws=[int(num[i,0]) for i in range(len(r))];de=int(de)
    assert all(sum(x*T[i,j] for i,x in zip(r,ws))==80*de*int(j==375) for j in range(376))
    z=dict(momentum=H.tolist(),pattern=PAT,planes=[[u.tolist(),v.tolist()] for u,v in bs[:len(V)]],support=[[i//len(ts),ts[i%len(ts)].tolist()] for i,x in zip(r,ws) if i<n0 and x],numerators=[str(x) for i,x in zip(r,ws) if i<n0 and x],auxiliary_rows=[i-n0 for i,x in zip(r,ws) if i>=n0 and x],auxiliary_numerators=[str(x) for i,x in zip(r,ws) if i>=n0 and x],denominator=str(de),checked=376,pins={p.name:h for p,h in hc.PINS.items()})
    (hc.HERE/'fixed-harmonic-planes-exact.json').write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print('exact normalization',len(z['support']),'products on',len(V),'planes, digits',len(str(de)),'seconds',round(monotonic()-st,1),flush=True)
if __name__=='__main__':run(int(sys.argv[1]),'--save' in sys.argv)

