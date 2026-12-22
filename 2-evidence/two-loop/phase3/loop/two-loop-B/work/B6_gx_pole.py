"""Rational GX pole summands on ordered soft contours, with the toric denominators retained."""
from B6_ordered_jet import F,P,delta,layout,quotient
from B6_central3321 import DOC,K,FLAGS,XI,controls
from A0010_modstate import V,np,frame,mass,AB
from A0010_allpull import minors_by_degree
from itertools import combinations
from functools import cache
def determinant_rows(L,R,A):
    a=[2*i+j for i in A for j in (0,1)]
    l=F.pack(L[:,a]);r=F.pack(R[:,a])
    # All 4-row minors from one exterior multiplication per physical frame row.
    prev={():F.unit}
    for n in range(1,5):
        new={}
        for h in combinations(range(6),n):
            v=sum((-1)**(n-1-j)*F.mul(prev[h[:j]+h[j+1:]],l[:,n-1,k]) for j,k in enumerate(h))
            new[h]=v%P
        prev=new
    out=[np.zeros(F.N,np.int64) for b in AB]
    for x,y in combinations(range(6),2):
        rest=tuple(i for i in range(6) if i not in (x,y));s=(-1)**(x+y-1)
        minor=prev[rest]
        for i,(a,b) in enumerate(AB):
            v=(F.mul(r[:,a,x],r[:,b,y])-F.mul(r[:,a,y],r[:,b,x]))%P
            out[i]=(out[i]+s*F.mul(v,minor))%P
    return np.stack(out,axis=-1)
def star(v):
    # As on a repeated linear bivector form in A's operators().
    out=np.zeros_like(v)
    for k,ab in enumerate(AB):
        e=15;s=1
        for i in ab:
            j=(i+2)%4;s*=(-1)**((e%(1<<j)).bit_count())*(1 if i<2 else -1);e^=1<<j
        n=AB.index(tuple(i for i in range(4) if e>>i&1));out[:,n]=s*v[:,k]%P
    return out
@cache
def probes(j):
    names=['psi'+str(j-3),('lowgrav' if j==3 else 'grav')+str(j-3)]
    rows=[];ww=set()
    for r in (0,1):
        for n in names:
            den=DOC[r]['denominators'][n];v=DOC[r]['channels'][n][2]
            ts=[(tuple((int(k)>>(8*f))&255 for f in range(4)),int(c)*pow(den,-1,P)%P) for k,c in v.items()]
            rows.append(ts);ww.update(x for q,c in ts for x in q)
    words=sorted(ww);pairs=sorted({q[:2] for ts in rows for q,c in ts}|{q[2:] for ts in rows for q,c in ts});ix={p:i for i,p in enumerate(pairs)}
    tabs=[]
    for ts in rows:
        tabs.append([(ix[q[:2]],ix[q[2:]],c) for q,c in ts])
    return words,np.array([[words.index(x) for x in p] for p in pairs]).T,tabs
def on_words(Z,v,ps,tabs):
    x=F.mul(Z,v[:,None,:]).sum(axis=2)%P;u,w=ps
    p=F.mul(x[:,u],x[:,w]);out=[]
    for ts in tabs:
        if not ts:out.append(np.zeros(F.N,np.int64));continue
        i,k,c=np.array(ts,dtype=np.int64).T;vv=F.mul(p[:,i],p[:,k])
        out.append((vv@c)%P)
    return np.stack(out,axis=1)
def compute(j,i,theta,flag,direct,only=None):
    order=[x for x in (3,6,4,5) if x!=j];local=[x for x in range(3,7) if x!=j];a=[3-K[x-3]+3*int(x==i) for x in order]
    remaining=[i]+[k for k in range(7) if k not in (j,i)]
    grp={}
    for lab in combinations(range(1,6),2):
        A=(0,*lab);d=delta(A,remaining,order);grp.setdefault(d,[]).append(A)
    sums=np.zeros(4,np.int64);detail={}
    for d,triples in grp.items():
        if only is not None:triples=[q for q in triples if q==only]
        if not triples:continue
        saved=F.setring;F.setring=lambda _:layout(2,order,local,a,d)
        try:L,R,row,pre,s=frame(j,i,4,theta,XI,FLAGS[flag],direct)
        finally:F.setring=saved
        words,ps,tabs=probes(j);Z=minors_by_degree(j,i,row,s,words,2)
        massv={(x,y):mass(L[:,2*x:2*x+2],L[:,2*y:2*y+2]) for x,y in combinations(range(6),2)}
        for A in triples:
            B=tuple(k for k in range(6) if k not in A)
            M=[[massv[k] for k in combinations(q,2)] for q in (A,B)];m=sum(M[0]);assert m==sum(M[1])
            source=sum(2*z[0]*z[1]*z[2]-m*sum(x*y for x,y in combinations(z,2)) for z in M)
            ss=F.const(-pre*source*pow(4,-1,P)).v
            raw=np.zeros((F.N,4),np.int64)
            for q in (A,B):
                v=determinant_rows(L,R,q)
                raw=(raw+on_words(Z,v,ps,tabs)+on_words(Z,star(v),ps,tabs))%P
            num=F.mul(raw,ss)
            vals=[quotient(num[:,n],m,a,d,1+n%2,order,local) for n in range(4)]
            detail[str(A)]=vals;sums=(sums+vals)%P
    return sums.reshape(2,2).tolist(),detail
def controls0():
    from A0010_sew import M
    F.setring((0,));l,t=M.m.frame(6,137);G=M.hard(l,t);L,R=G[:4],G[4:]
    Li,dl=V.integers(L);Ri,dr=V.integers(R);qs=list(combinations(range(6),3))
    for i,ab in enumerate(AB):
        ref=V.vectors(Li,Ri,ab)['T'];den=pow(dl**4*dr**2,-1,P)
        for q in qs:
            a,b,c=q;v=determinant_rows(L,R,q)
            assert int(ref[36*a+6*b+c])*den%P==v[0,i]
    print('120 raw triple Plucker controls passed')
if __name__=='__main__':controls0()

