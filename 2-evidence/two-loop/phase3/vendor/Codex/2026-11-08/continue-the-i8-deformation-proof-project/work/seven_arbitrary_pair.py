"""General actual seven-wave pair root, with rational Darboux reduction and chiral transport."""
from functools import cache
from itertools import combinations
from math import prod
import json,sys
import numpy as np
import seven_arbitrary_triple as S
import seven_actual_order3_pair as A
CH=S.CH;W=S.W;D=S.D;T=S.T;M=S.M;P=S.P;Q=S.Q;J=S.J;V=A.V

def symbasis(rows,form,n):
    rows=list(rows);ps=[];qs=[]
    while len(ps)<n:
        i,j=next((i,j) for i,j in combinations(range(len(rows)),2) if rows[i]@form@rows[j])
        u,v=rows[i],rows[j];v=v/(u@form@v)
        ps.append(u);qs.append(v)
        rows=[w-v*(u@form@w)+u*(v@form@w) for k,w in enumerate(rows) if k not in (i,j)]
    return ps,qs

def omega(L):
    pairs=list(combinations(range(4),2))
    ker=P.kernel([[D.pp(L,i)[a,b] for a,b in pairs] for i in range(6)]);assert len(ker)==1
    O=np.zeros((4,4),dtype=object)
    for (i,j),x in zip(pairs,ker[0]):O[i,j]=x;O[j,i]=-x
    g=S.pf(O);assert g
    a,b=symbasis(np.eye(4,dtype=int).astype(object),O,2)
    U=P.reverse(np.column_stack((a[0],b[0],a[1],b[1])))
    assert np.array_equal(U.T@P.O0[:4,:4]@U,O) and S.N.det(U)==g
    return g,O,U

def companion(a):
    return np.array([0,Q(1)/a[0]] if a[0] else [-Q(1)/a[1],0],dtype=object)

def fused(z,B,gs):
    X=np.array(z,dtype=object,copy=True)
    for i in (0,1):X[:,2*i:2*i+2]=X[:,2*i:2*i+2]@gs[i]
    h=X[:,0]-X[:,2];p=next(i for i,x in enumerate(h) if x)
    zz=[]
    for k,x in enumerate(X):
        if k==p:continue
        w=x-X[p]*(h[k]/h[p]);zz.append(np.concatenate(([w[0],w[1]+w[3]],w[4:])))
    return (-1)**p*h[p],zz

def prepare(p,m,z,C,spin_degree=24):
    ix=[2*i+j for i in [*C,*[k for k in range(7) if k not in C]] for j in (0,1)]
    p,m=p[:,ix],m[:,ix]
    la,lb=T.block(p,0),T.block(p,1)
    ker=P.kernel(np.column_stack((la,-lb)));assert len(ker)==1
    a,b=ker[0][:2],ker[0][2:];s=la@a
    g=[np.column_stack((a,companion(a))),np.column_stack((b,companion(b)))]
    ca,cb=la@g[0][:,1],lb@g[1][:,1];t=M.vol(s,ca,cb)
    h=[]
    for i in (0,1):
        c=M.coords(T.block(m,i),t);h.append(np.column_stack((c,companion(c))))
    L=np.column_stack((s,ca+cb,p[:,4:]));Lt=np.column_stack((t,sum(T.block(m,i)@h[i][:,1] for i in (0,1)),m[:,4:]))
    assert all(np.array_equal(M.anti(*T.block(L,i).T),D.pp(Lt,i)) for i in range(6))
    gg,Om,U=omega(L)
    cs=[M.coords(T.block(Lt,i),Om.T@T.block(L,i)) for i in range(6)]
    assert all(S.N.det(k)==gg for k in cs)
    ps,qs=symbasis(P.kernel(L@P.J),P.J,2);R=np.array(ps+qs,dtype=object)
    G=np.vstack((U@L,R));assert np.array_equal(R@P.J@R.T,M.L.J)
    rows=[];coeff=-Q(1);na=0
    for k,zz in enumerate(z):
        f,yy=fused([w[ix] for w in zz],p if k<2 else m,g if k<2 else h)
        out=[]
        for w0 in yy:
            w=w0 if k<2 else np.concatenate([w0[2*i:2*i+2]@q for i,q in enumerate(cs)])
            assert not any(L@P.J@w)
            out.append(w@P.J@R.T@(-M.L.J))
        rows.append(out);coeff*=f
        if k>=2:na+=len(out)
    assert not na%2,'retained parity-even test requires an even anti degree'
    assert spin_degree%4==0
    return G,rows,coeff/gg**(spin_degree//4+na//2)

def mod(x,p):
    v=Q(x)
    return int(v.numerator%p)*pow(int(v.denominator%p),-1,p)%p
def matmod(X,p):
    return np.array([[mod(v,p) for v in row] for row in X],dtype=np.int64)

@cache
def factor(p):
    sol,_=V.inputs()
    return V.op(p),V.J.tables(),np.array([mod(x,p) for x in sol],dtype=np.int64)

def mod_read(G,rows,scalar,p):
    (op,bs),tabs,c=factor(p)
    L=matmod(G[:4],p);R=matmod(G[4:],p);pivs=P.rref(G[:4])[1]
    U=np.stack((L,0*L,0*L));K=np.eye(12,dtype=np.int64)[:,pivs]
    dd=-V.J.K.Ji@R.T%p
    a=V.J.calc(tabs,op,(U,K,dd),p,0)[0]
    raw=V.raw((a[:,-1]-a[:,:139]@c)%p,bs,p)[:,0]
    ds=[]
    for z in rows:
        k=len(z);ds.append({sum(1<<i for i in v):mod(S.N.det(np.array(z,dtype=object)[:,v]),p) if k else 1 for v in combinations(range(4),k)})
    val=0
    for i in range(65536):
        if not raw[i]:continue
        k,sg=A.F.star(i)
        # Add each original state and its conjugate separately, including partners with zero raw entry.
        for m,s in ((i,1),(k,sg)):
            q=sum(x*prod(ds[j].get((mk>>(4*j))&15,0) for j in range(4)) for mk,x in CH.rotation(4,m).items())
            val=(val+s*int(raw[i])*q)%p
    return val*mod(scalar/32,p)%p

def run(prime):
    p,m,g,h,a,c,d,seed,ms,sl,rng=W.line_fixture();rows=[M.tests(B,rng,3) for B in (p,p,m,m)]
    out=[];file=P.root/f'seven-ward-line-central-pairs-{prime}.json'
    for i,C in enumerate(W.cuts[:21]):
        z=-ms[i]/sl[i];l,t=p+z*p@g,m+z*m@h
        rr=[[row+z*row@k for row in us] for us,k in zip(rows,(g,g,h,h))]
        G,yy,scalar=prepare(l,t,rr,C);out.append(mod_read(G,yy,scalar,prime))
        file.write_text(json.dumps(dict(prime=prime,values=out)))
        print('pair root',i+1,out[-1],flush=True)
    tri=json.loads((P.root/'seven-ward-line-central-triples.json').read_text())['values']
    vs=out+[mod(Q(x),prime) for x in tri]
    read=sum(x*mod(1/v,prime) for x,v in zip(vs,ms))%prime
    file.write_text(json.dumps(dict(prime=prime,values=out,full_septimal_read=read)))

if __name__=='__main__':run(int(sys.argv[1]) if len(sys.argv)>1 else 30011)
