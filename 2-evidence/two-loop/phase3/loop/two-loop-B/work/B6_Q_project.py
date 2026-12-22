"""Exact dual contraction of the Bose orbits with per-jet-order denominator scaling."""
from B6_Q_contacts import S,J,X,np,fmpq,setup,lcm
from B6_exact_six import V,mats,pa,pb,off,AB
from B6_Q_pole import smul
from itertools import combinations_with_replacement,product
from functools import cache
from collections import Counter,defaultdict
from math import prod
from flint import fmpz
def scaleframe(L,R):
    vals=[J.const(y).v for A in (L,R) for y in A.flat];d0=lcm(*(int(fmpq(v[0]).q) for v in vals))
    ds=[sum(e) for e in J.coords];powers=defaultdict(int)
    @cache
    def factors(n):return [(int(p),int(v)) for p,v in fmpz(n).factor()]
    for i,n in enumerate(ds):
        if not n:continue
        dn=lcm(*(int(fmpq(v[i]).q) for v in vals))
        for p,h in factors(dn):
            base=d0
            while base%p==0:h-=1;base//=p
            powers[p]=max(powers[p],(h+n-1)//n)
    scale=prod(p**v for p,v in powers.items());wp=[scale**e for e in ds]
    def scaled(A):
        return np.array([J.Q(tuple(x*y for x,y in zip(J.const(z).v,wp))) for z in A.flat],dtype=object).reshape(A.shape)
    return scaled(L),scaled(R),scale
def project(L,R,tests):
    # tests contain shifted target exponent, three integral detector tensors, and their denominators.
    L,R,scale=scaleframe(L,R)
    sm,feat,dl,dr=S.features(L,R);den,rows=S.exactmodel();nc=len(den);m4,w1=S.polar()
    ps=list(combinations_with_replacement(range(4),2));fs=list(combinations_with_replacement(range(4),4))
    mats1=np.array([[fs.index(tuple(sorted(x+y))) for y in ps] for x in ps])
    (aa,bb),o=S.oddform();xp=np.array(J.coords,dtype=np.int64)
    factors=np.array([scale**int(sum(e)) for e in J.coords],dtype=object)
    masks=np.array(list(product((0,1),repeat=4))[1:],dtype=np.int64);degrees=xp@masks.T
    def valuation(a):
        active=np.flatnonzero(np.any(a!=0,axis=tuple(range(1,a.ndim))))
        return degrees[active].min(axis=0) if len(active) else np.full(15,1000,dtype=np.int64)
    @cache
    def mono(k):
        if not k:return J.unit
        if len(k)==1:return sm[:,k[0]]
        u=len(k)//2;return smul(mono(k[:u]),mono(k[u:]))
    @cache
    def atom(b,k):
        x,y=[feat[:,v] for v in k]
        if b==2:v=smul(x[:,pa],y[:,pb])+smul(x[:,pb],y[:,pa])*off
        else:v=(smul(x[:,aa],y[:,bb])-smul(x[:,bb],y[:,aa]))@o
        return v,valuation(v)
    trace=Counter()
    for q in product(range(6),repeat=4):
        w=prod(V.js[i] for i in q)
        if w:trace[tuple(sorted(q))]+=w
    m0=np.array([trace[q]*16*dr**8 for q in S.four],dtype=object)
    raw=np.zeros((len(tests),3,nc),dtype=object);tr=[]
    for k,ws,ds in tests:
        qvs=[]
        for b,u in enumerate(ws):
            if u is None or not np.any(u):qvs.append(None);continue
            v=u*factors[:,None]
            if b==0:U=v[:,:,None];vec=v[:,0]
            elif b==1:U=X.prodconst(v,w1.T)[:,mats1];vec=None
            else:
                y=X.prodconst(v,m4.T);U=y[:,mats];vec=y@m0
            qvs.append((U,k@masks.T-valuation(U),vec))
        tr.append(qvs)
    for (b,d),tab in rows.items():
        if not any(q[b] is not None for q in tr):continue
        if not d:
            for mass,u,v,c in tab:
                num=mono(mass)
                if not np.any(num):continue
                for j,(k,ws,ds) in enumerate(tests):
                    if tr[j][b] is None:continue
                    vec=tr[j][b][2];val=sum(num[a]*vec[h] for a,h in J.dots[J.coords.index(tuple(k))])
                    if val:raw[j,b]+=val*c.astype(object)
            continue
        groups=defaultdict(list)
        for mass,u,v,c in tab:
            if np.any(mono(mass)):groups[mass,u].append((v,c))
        for (mass,u),edges in groups.items():
            left,mn=atom(b,u)
            if mass:left=smul(left,mono(mass));mn=valuation(left)
            if min(mn)>=1000:continue
            for j,(k,ws,ds) in enumerate(tests):
                if tr[j][b] is None:continue
                U,cap,_=tr[j][b]
                if np.any(mn>cap):continue
                live=[(vv,c) for vv,c in edges if np.all(mn+atom(b,vv)[1]<=cap)]
                if not live:continue
                ends=J.dots[J.coords.index(tuple(k))]
                use=sorted({a for a,h in ends if any(np.any(atom(b,vv)[0][h]) for vv,c in live)})
                rows0={a:sum((left[i]@U[t] for i,t in J.dots[a] if np.any(left[i]) and np.any(U[t])),np.zeros(left.shape[1],dtype=object)) for a in use}
                terms=[(a,h) for a,h in ends if a in rows0 and np.any(rows0[a])]
                for vv,c in live:
                    v=atom(b,vv)[0];val=sum(rows0[a]@v[h] for a,h in terms)
                    if val:raw[j,b]+=val*c.astype(object)
    out=np.zeros((len(tests),nc),dtype=object)
    norm=(dl**24,dl**24*dr**8*16*24,dl**24*dr**8*16*80*24)
    for j,(k,ws,ds) in enumerate(tests):
        for c in range(nc):
            out[j,c]=-sum(fmpq(raw[j,b,c],int(den[c])*norm[b]*ds[b]*scale**sum(k)) for b in range(3))
    return out
