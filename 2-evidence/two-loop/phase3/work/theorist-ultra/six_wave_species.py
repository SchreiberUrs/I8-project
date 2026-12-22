"""Six-momentum Fourier tests with a common decomposable horizontal spinor or unrestricted polarizations."""
from five_wave_ordinary import np,hc,compile_pattern,features,evaluate,sewn,P,pivots,Projection,pf,gz,system,flint_types,unit,source_graphs
from lagrangian_exact_detector import primes
from math import prod,factorial
from hashlib import sha256
from time import monotonic
import json,sys
def frame(i,kind):
    rng=np.random.default_rng(42527+193*i)
    while True:
        h=np.vstack((unit,rng.choice([-2,-1,1,2],(2,4))))
        if np.array_equal(h[4],h[5]):continue
        if kind=='plane':
            b=rng.integers(-2,3,(2,4));a=rng.integers(-2,3,(6,2))@b
        else:a=rng.integers(-2,3,(6,4))
        C=np.array([[v[j]*w[k]-v[k]*w[j] for j in range(4) for k in range(j+1,4)] for v,w in zip(h,a)])
        if np.all(np.any(C,axis=1)) and len(pivots(C,1009)[0])==(5 if kind=='plane' else 6):return h,a
def run(n,pat,kind,save):
    st=monotonic();keys,terms=compile_pattern(pat);V=np.array([features(*frame(i,kind)) for i in range(n)],np.int64)
    print('six-mode features',len(keys),'entries',len(terms),'max value',abs(V).max(),'seconds',round(monotonic()-st,1),flush=True)
    A=evaluate(keys,terms,V,P);Y=np.asarray(sewn(pat,V,P),np.int64);pr=Projection(P);star=np.array([pf(x,P) for x in gz('local-data')['particular']],np.int64);assert np.array_equal(80*(A@star%P)%P,Y)
    b,u=pr.project(A);m=np.column_stack((b,u,Y));c=pivots(m,P)[0];print(kind,pat,'raw',len(pivots(A,P)[0]),'with source',len(c),'adds',430 in c,'seconds',round(monotonic()-st,1),flush=True)
    if not save:return
    name='six-'+kind+'-'+''.join(map(str,pat))
    np.savez_compressed(hc.HERE/(name+'-1009.npz'),binary=A.astype(np.uint16),source80=Y.astype(np.uint16))
    if 430 not in c:return
    order=factorial(8)//prod(factorial(m) for m in pat);bd=order*max(42,sum(map(abs,source_graphs()[1])))*int(abs(V).max())**7
    table=np.zeros((n,788),dtype=object);M=1;used=[]
    for p in primes():
        ap=evaluate(keys,terms,V,p);yp=sewn(pat,V,p);z=np.column_stack((ap,yp)).astype(np.int64)
        table+=M*np.asarray((z-np.asarray(table%p,np.int64))*pow(M,-1,p)%p,dtype=object);M*=p;used.append(p)
        if M>2*bd:break
    table=np.where(2*table>M,table-M,table);assert int(abs(table).max())<=bd and np.array_equal(np.asarray(table%P,np.int64),np.column_stack((A,Y)))
    T=system(table[:,:-1],table[:,-1]);m=np.asarray(T%P,np.int64);c=pivots(m,P)[0];r=pivots(m[:,c].T,P)[0];Z,R=flint_types()
    v=R(Z(T[r][:,c].tolist()).transpose()).solve(R(Z([[80*int(j==375)] for j in c])),algorithm='dixon')
    ni,de=v.numer_denom();ws=[int(ni[i,0]) for i in range(len(r))];de=int(de)
    assert all(sum(w*T[i,j] for w,i in zip(ws,r))==80*de*int(j==375) for j in range(376))
    z=dict(pattern=pat,kind=kind,samples=n,support=[i for i in r if i<n],numerators=[str(w) for w,i in zip(ws,r) if i<n],auxiliary_rows=[i-n for i in r if i>=n],auxiliary_numerators=[str(w) for w,i in zip(ws,r) if i>=n],denominator=str(de),CRT_primes=used,bound=str(bd),pins={p.name:h for p,h in hc.PINS.items()})
    (hc.HERE/(name+'-exact.json')).write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print('exact normalized',len(z['support']),'six-wave products, denominator digits',len(str(de)),'seconds',round(monotonic()-st,1),flush=True)
if __name__=='__main__':run(int(sys.argv[1]),tuple(map(int,sys.argv[2])),sys.argv[3],'--save' in sys.argv)

