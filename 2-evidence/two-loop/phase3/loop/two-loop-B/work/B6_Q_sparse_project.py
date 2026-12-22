"""Exact Bose contraction, caching only Taylor coefficients reachable by each test."""
from B6_Q_project import S,J,X,np,fmpq,scaleframe,product,prod,cache,V,pa,pb,off,mats,Counter,combinations_with_replacement
from math import lcm
def project(L,R,tests):
    L,R,scale=scaleframe(L,R);sm,feat,dl,dr=S.features(L,R);den,rows=S.exactmodel();nc=len(den)
    m4,w1=S.polar();ps=list(combinations_with_replacement(range(4),2));fs=list(combinations_with_replacement(range(4),4))
    m1=np.array([[fs.index(tuple(sorted(x+y))) for y in ps] for x in ps]);(aa,bb),o=S.oddform()
    xp=np.array(J.coords,dtype=np.int64);masks=np.array(list(product((0,1),repeat=4))[1:],dtype=np.int64)
    degrees=xp@masks.T;eindex={e:i for i,e in enumerate(J.coords)};factors=np.array([scale**sum(e) for e in J.coords],dtype=object)
    inf=np.full(15,10**5,dtype=np.int64)
    def minimum(s):return degrees[s].min(axis=0) if np.any(s) else inf
    def support(v):return np.any(v!=0,axis=tuple(range(1,v.ndim)))
    fhas=np.any(feat!=0,axis=2).T.copy();fmin=np.array([minimum(s) for s in fhas])
    @cache
    def lv(p):return fmin[p[0]]+fmin[p[1]]
    @cache
    def eligible(p):return np.all(degrees>=lv(p),axis=1)
    @cache
    def atom(b,p,t):
        if not eligible(p)[t]:return None
        u,v=p
        iy=[(i,k) for i,k in J.dots[t] if fhas[u,i] and fhas[v,k]]
        if not iy:return None
        if b==2:
            z=sum(feat[i,u,pa]*feat[k,v,pb]+feat[i,u,pb]*feat[k,v,pa]*off for i,k in iy)
        else:
            z=sum(feat[i,u,aa]*feat[k,v,bb]-feat[i,u,bb]*feat[k,v,aa] for i,k in iy)@o
        return z if np.any(z) else None
    @cache
    def mono(p):
        if not p:return J.unit
        if len(p)==1:return sm[:,p[0]]
        n=len(p)//2;a=mono(p[:n]);bb0=mono(p[n:]);ha=a!=0;hb=bb0!=0
        return np.array([sum(a[i]*bb0[k] for i,k in ij if ha[i] and hb[k]) for ij in J.dots],dtype=object)
    @cache
    def mv(p):return minimum(mono(p)!=0)
    trace=Counter()
    for q in product(range(6),repeat=4):
        w=prod(V.js[i] for i in q)
        if w:trace[tuple(sorted(q))]+=w
    m0=np.array([trace[q]*16*dr**8 for q in S.four],dtype=object)
    testdata={};tids=[]
    for j,(k,ws,ds) in enumerate(tests):
        t=eindex[tuple(k)];tids.append(t)
        for b,u in enumerate(ws):
            if u is None or not np.any(u):continue
            v=u*factors[:,None]
            if b==0:U=v[:,:,None];vec=v[:,0]
            elif b==1:U=X.prodconst(v,w1.T)[:,m1];vec=None
            else:
                y=X.prodconst(v,m4.T);U=y[:,mats];vec=y@m0
            hh=support(U);mi=minimum(hh)
            testdata[j,b]=(U,hh,mi,degrees[t]-mi,vec)
    @cache
    def applied(j,b,p,t):
        U,hh,mi,cc,_=testdata[j,b]
        if np.any(mi+lv(p)>degrees[t]):return None
        parts=[]
        for i,h in J.dots[t]:
            if hh[h]:
                a=atom(b,p,i)
                if a is not None:parts.append(a@U[h])
        if not parts:return None
        a=sum(parts);return a if np.any(a) else None
    @cache
    def join(j,b,p,q,t):
        U,hh,mi,cc,_=testdata[j,b]
        if np.any(mi+lv(p)+lv(q)>degrees[t]):return 0
        s=0
        for h,i in J.dots[t]:
            if not eligible(q)[i]:continue
            v=atom(b,q,i)
            if v is None:continue
            a=applied(j,b,p,h)
            if a is not None:s+=a@v
        return s
    @cache
    def mass_terms(j,p):return [(a,h) for a,h in J.dots[tids[j]] if mono(p)[a]]
    raw=np.zeros((len(tests),3,nc),dtype=object)
    for (b,d),tab in rows.items():
        js=[j for j in range(len(tests)) if (j,b) in testdata]
        if not js:continue
        for mass,p,q,coeff in tab:
            m=mono(mass)
            if not np.any(m):continue
            for j in js:
                U,hh,mi,space,vec=testdata[j,b]
                if d:
                    if np.any(mv(mass)+lv(p)+lv(q)>space):continue
                    val=sum(m[a]*join(j,b,p,q,h) for a,h in mass_terms(j,mass))
                else:val=sum(m[a]*vec[h] for a,h in mass_terms(j,mass))
                if val:raw[j,b]+=val*coeff.astype(object)
    norm=(dl**24,dl**24*dr**8*16*24,dl**24*dr**8*16*80*24)
    return np.array([[-sum(fmpq(raw[j,b,c],int(den[c])*norm[b]*ds[b]*scale**sum(k)) for b in range(3)) for c in range(nc)] for j,(k,ws,ds) in enumerate(tests)],dtype=object)

