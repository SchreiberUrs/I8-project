"""Fixed degenerate horizontal Killing generator at the first transverse derivative."""
from fixed_cubic_shear import variation,raw,sample_rows,waves,bound,mod,primes,np,hc,P,Projection,pivots,system,flint_types
from hashlib import sha256
from time import monotonic
import json,sys
def run(n,save):
    st=monotonic();m=[];V=[];counts=[]
    for i in range(0,n,12):
        z=raw(sample_rows(min(12,n-i),i));w=waves(len(z[0]),i,False);q=variation(z,w,0);d=variation(z,w,1)
        full=variation(z,w)
        assert all(np.array_equal(x[1]+y[1],s[1]) for x,y,s in zip(q,d,full))
        b=bound(q);a=mod(q,P);m.append(a)
        if save:
            M=1;t=np.zeros_like(a,dtype=object)
            for k,p in enumerate(primes(),1):
                u=mod(q,p);t+=M*np.asarray((u-np.asarray(t%p,np.int64))*pow(M,-1,p)%p,dtype=object);M*=p
                if M>2*b:break
            t=np.where(2*t>M,t-M,t);assert np.array_equal(np.asarray(t%P,np.int64),a);V.append(t);counts.append(k)
    m=np.vstack(m);pr=Projection(P);b,u=pr.project(m[:,:-1]);c=pivots(np.column_stack((b,u,m[:,-1])),P)[0]
    print('fixed plane bivector, fixed rank-one cubic',n,'ranks',len(pivots(m[:,:-1],P)[0]),len(c),'source adds',430 in c,'seconds',round(monotonic()-st,1),flush=True)
    if not save or 430 not in c:return
    V=np.vstack(V);T=system(V[:,:-1],V[:,-1]);r=np.asarray(T%P,np.int64);cols=pivots(r,P)[0];rows=pivots(r[:,cols].T,P)[0];Z,R=flint_types()
    s=R(Z(T[rows][:,cols].tolist()).transpose()).solve(R(Z([[80*int(j==375)] for j in cols])),algorithm='dixon');u,de=s.numer_denom();ws=[int(u[i,0]) for i in range(len(rows))];de=int(de)
    assert all(sum(w*T[r,j] for w,r in zip(ws,rows))==80*de*int(j==375) for j in range(376))
    obj=dict(plane='(0,2)',samples=n,support=[r for r in rows if r<n],numerators=[str(w) for w,r in zip(ws,rows) if r<n],auxiliary_rows=[r-n for r in rows if r>=n],auxiliary_numerators=[str(w) for w,r in zip(ws,rows) if r>=n],denominator=str(de),checked=376,crt_rounds=counts,pins={p.name:h for p,h in hc.PINS.items()})
    (hc.HERE/'split-cubic-exact.json').write_text(json.dumps(obj,indent=2)+'\n',encoding='ascii')
    print('normalized fixed simple bivector',len(obj['support']),'denominator digits',len(str(de)),flush=True)
if __name__=='__main__':run(int(sys.argv[1]),'--save' in sys.argv)

