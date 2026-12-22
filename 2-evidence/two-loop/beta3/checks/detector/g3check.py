# Independent re-enumeration of the R207 DIRECT sec.3 count at (h,j)=(9,14), following the text of DIRECT sec.3.
from collections import Counter
from functools import lru_cache
@lru_cache(None)
def ext_char(v,n):
    # character (second GL2 exponent) of Lambda^v of the letters {(m,e): m>=0, 0<=e<=3+m}, total degree n
    letters=[(m,e) for m in range(n+1) for e in range(4+m)]
    # dp over letters, 0/1 choice
    dp={(0,0):Counter({0:1})}
    for (m,e) in letters:
        new={k:Counter(c) for k,c in dp.items()}
        for (t,d),c in dp.items():
            if t<v and d+m<=n:
                tgt=new.setdefault((t+1,d+m),Counter())
                for w,cc in c.items(): tgt[w+e]+=cc
        dp=new
    return dp.get((v,n),Counter())
def kos(v,n,j):
    a,b,c=ext_char(v,n),ext_char(v,n-1),ext_char(v,n-2)
    return a[j]-b[j]-b[j-1]+c[j-1]
def mult(v,n,l): return kos(v,n,l)-kos(v,n,l-1)
def parts(t):
    return [(i,l,k) for k in range(t//3+1) for l in range(k,(t-k)//2+1) for i in [t-k-l] if i>=l]
h,j=9,14
s=h+4-j
print('s=',s)
total=0
for v in range(2,h+1):
    for N in range(0,20):
        k=v+2*N
        if k<3: continue
        out=[]
        for side in (0,1):
            t=h-v-side
            if t<0: continue
            for (i,l,tt) in parts(t):
                Q=(2-tt,1-l,-i); Qp=tuple(x+8-v-N for x in Q); want=(4,3)+Q
                if any(x not in want for x in Qp): continue
                rest=list(want)
                for x in Qp: rest.remove(x)
                x,y=sorted(rest,reverse=True)
                a,b=x+8-N,y+9-N
                if b<0: continue
                q=sum(z<u for z in Qp for u in (x,y))+(side if v+N!=8 else 0)
                out.append((side,(i,l,tt),(a,b),q))
        if not out: continue
        qreq=k-(15-h-s)
        for side,p,tau,q in out:
            if v+N==8 or q==qreq:
                pass
        sumry=Counter((side,tau,q) for side,p,tau,q in out)
        flag=[(sd,tau,q) for (sd,tau,q) in sumry if q==qreq]
        if v+N==8 or flag:
            print('v,N',(v,N),'qreq',qreq,'sectors (side,tau,q):count',dict(sumry))
        elif qreq>=0 and qreq<=6:
            print('  passes weight test, v,N',(v,N),'required q',qreq,'actual q',sorted(set(q for _,_,q in sumry)))
# survivor
print('kos(3,5,7)=',kos(3,5,7),'parts',ext_char(3,5)[7],ext_char(3,4)[7],ext_char(3,4)[6],ext_char(3,3)[6])
print('kos(3,5,6)=',kos(3,5,6),'parts',ext_char(3,5)[6],ext_char(3,4)[6],ext_char(3,4)[5],ext_char(3,3)[5])
print('multiplicity m(3,5,7)=',mult(3,5,7))
print('partitions of 6 and 5:',len(parts(6)),len(parts(5)))
