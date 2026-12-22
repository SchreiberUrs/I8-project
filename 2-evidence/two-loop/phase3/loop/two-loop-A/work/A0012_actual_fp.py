"""Actual E=12 screened 10C FP word: one form at the H derivative of the
SUSY FP flux, nine on the long ghost line, a short ghost, and a short metric
ending in the linear spin-connection FP vertex. Leading-weight polynomial."""
from A0012_actual_cs import *
from A0012_unmarked_sunset import gamma4,slash,tracepair,multiply,bound
from itertools import combinations_with_replacement
def fm(z):return sum((v*gamma4(int(m)) for m,v in z.items()),csr_matrix((32,32),dtype=np.int64))
def unitF(row,o,a):
    H,V,P=chart();fs,_=vp.load_public();A=8+o;S=9-o;bs,ph,_=sector(P,H,V,o,a)
    z=[unit_current(form(H[i],tuple(fs[row][2][i])+(0,))[1][1],-3) for i in range(8)]+[None,None]
    z[A]=unit_current(bs,3);z[S]=unit_current(ph['C'],-1)
    return H,[exterior(vec(tuple(h)+(0,)*6),pol) for h,(pol,s) in zip(H,z)],prod(y[1] for y in z)
@cache
def static(row,o,a,endpoint):
    H,F,fac=unitF(row,o,a);Gg=free()[1];Y=[]
    for i,j in combinations_with_replacement(range(11),2):
        h={(i,j):1,(j,i):1};tr=BR.trh(h)
        f=BR.hact(h,F[endpoint]);z={}
        BR.cmpadd(z,2,f);BR.cmpadd(z,-tr,F[endpoint]);W=fm(z)
        if W.nnz:Y.append((i,j,W))
    return H,[fm(v) for v in F],Y,fac
def bubble(Y,r,s):
    Z=csr_matrix((32,32),dtype=np.int64);g=free()[1];S=slash(s);T=slash(r)
    for i,j,V in Y:
        W=-2*int(G['dual'](i)==j)*T
        if j<len(r) and r[j]:W-=9*r[j]*g[G['dual'](i)]
        if i<len(r) and r[i]:W-=9*r[i]*g[G['dual'](j)]
        if W.nnz:Z+=V@S@W
    return Z
def evalnum(row,o,a,end,path,q,exact=False):
    H,F,Y,fac=static(row,o,a,end);k=q;A=zm(slash(k)) if exact else slash(k)
    for i in path:
        k=add(k,H[i]);u=F[i]@slash(k)
        if exact:
            A=zmul(A,zm(u))
            if not A:return 0,0
        else:
            A=A@u;A.data%=65537;A.eliminate_zeros()
            if not A.nnz:return 0,0
    if exact:return tuple(zpair(A,zt(zm(bubble(Y,k,k)))) for k in (q,R))
    return tuple(tracepair(A,bubble(Y,k,k))%65537 for k in (q,R))
def pilot():
    rng=Random(5521);q=(2,-1,3,5,2);fs,w=vp.load_public();vp.load_public=lambda:(fs,w)
    rows=[i for i,v in enumerate(w) if v];t=perf_counter();out=[]
    for j in range(1500):
        row=rows[(j//32)%4];o=(j//16)%2;a=(j//4)%4
        end=rng.randrange(8);path=[i for i in range(10) if i!=end];rng.shuffle(path)
        z=evalnum(row,o,a,end,tuple(path),q)
        if any(z):
            v=evalnum(row,o,a,end,tuple(path),q,True);assert z==tuple(x%65537 for x in v)
            out.append([row,o,a,end,path,list(map(str,v)),str(static(row,o,a,end)[3])])
            if len(out)==4:break
    return dict(tested=j+1,nonzero=out,seconds=perf_counter()-t)
if __name__=='__main__':print(json.dumps(pilot(),indent=2))

