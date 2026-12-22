"""Ordinary ten-C FP cycle, external forms on both oriented ghost arcs,
one bare form between the two cubic FP flux endpoints."""
from A0012_actual_fp import *
from A0012_unmarked_sunset import C3,mask,weightsign,M3
from A0012_physical_kernels import mod
@cache
def external(row,o,a):
    H,V,P=chart();fs,_=vp.load_public();A=8+o;S=9-o;bs,ph,_=sector(P,H,V,o,a)
    pol=[to_int(form(H[i],tuple(fs[row][2][i])+(0,))[1][1]) for i in range(8)]+[None,None]
    pol[A]=to_int(bs);pol[S]=to_int(ph['C'])
    F=[to_int(exterior(vec(p),y)) for p,(y,co) in zip(P,pol)]
    return P,[fm(y) for y,c in F],prod(c for y,c in pol)*prod(c for y,c in F)
@cache
def endpoints(r):
    C=free()[0].tocsc();out=[];X=[fm(exterior(vec(r),{m:1})) for m in M3]
    for i in range(165):
        j=int(C.indices[C.indptr[i]]);w=int(C.data[C.indptr[i]])
        if X[i].nnz and X[j].nnz:out.append((X[i],X[j],w))
    return out
def values(row,o,a,path,n,q,r,pmod=65537):
    P,F,fac=external(row,o,a)
    def arc(k,labels):
        co,ms=to_int(sparse(k));kk=tuple(co.get(i,0) for i in range(11));x=slash(kk);unit=ms
        for i in labels:
            k=add(k,P[i]);co,ms=to_int(sparse(k));kk=tuple(co.get(i,0) for i in range(11))
            unit*=ms;u=F[i]@slash(kk)
            if pmod:x=mod(x@mod(u,pmod),pmod)
            else:x=zmul(x if isinstance(x,tuple) else zm(x),zm(u))
        return x,unit,k
    A,u,k=arc(q,path[:n]);B,v,_=arc(add(k,scale(-1,r)),path[n:])
    if (isinstance(A,tuple) and not A) or (not isinstance(A,tuple) and not A.nnz):return 0
    if (isinstance(B,tuple) and not B) or (not isinstance(B,tuple) and not B.nnz):return 0
    if pmod:
        z=sum(s*tracepair(mod(X@A,pmod),mod(Y@B,pmod)) for X,Y,s in endpoints(r))
        w=fac*u*v
        return z*w.numerator*pow(w.denominator,-1,pmod)%pmod
    return fac*u*v*sum(w*zpair(zmul(zm(X),A),zt(zmul(zm(Y),B))) for X,Y,w in endpoints(r))
def pilot():
    rng=Random(98214);fs,w=vp.load_public();vp.load_public=lambda:(fs,w)
    rows=[i for i,v in enumerate(w) if v];q=(2,1,-2,1,3,0,2,-1,0,3,1);r=(1,-1,2,3,1,2,0,-2,1,-1,2)
    out=[];t=perf_counter()
    for j in range(1500):
        i=rows[(j//32)%4];o=(j//16)%2;a=(j//4)%4;n=1+j%9
        p=list(range(10));rng.shuffle(p);v=values(i,o,a,p,n,q,r)
        if v:
            z=values(i,o,a,p,n,q,r,None);assert v==z.numerator*pow(z.denominator,-1,65537)%65537
            out.append([i,o,a,p,n,v,str(z)])
            if len(out)==4:break
    return dict(tests=j+1,nonzero=out,q=q,r=r,seconds=perf_counter()-t)
if __name__=='__main__':print(json.dumps(pilot(),indent=2))

