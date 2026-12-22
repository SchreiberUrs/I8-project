"""An independent covariant D^10 R F^8 nine-field family with a four-strength curvature contraction."""
from clebsch_curvature_direct import *
@lru_cache(None)
def ev(i):return tuple(int(j==i) for j in range(11))
def pad(k):return tuple(k)+(0,)*(11-len(k))
def onevec(x):return tuple(x.get(1<<i,0) for i in range(11))
def hget(H,i,j):return H.get((i,j),0)
def core(H,p,A,B,Y,C,U,V):
    x=ivec(p,ivec(U,A));y=ivec(p,ivec(V,B))
    left={i:ivec(onevec(ivec(ev(i),x)),Y) for i in {a for a,b in H}}
    right={j:ivec(onevec(ivec(ev(j),y)),C) for j in {b for a,b in H}}
    return 4*sum(val*ip(left[i],right[j]) for (i,j),val in H.items())
def topH(F,K,weight):
    t=stress(F,K);trace=Q(tr(t),9)
    return clean({(i,j):-(t.get((i,j),0)-(i==r.dual(j))*trace) for i,j in product(range(11),repeat=2) if wgt(1<<i)+wgt(1<<j)==weight})
def Gcov(u,z):
    return ivec(u,z)
def data(d,i,rho,o,ax):
    bi=8+o;si=9-o;kb=pad(hc.geom()[bi]);ks=pad(hc.geom()[si])
    wv=list(fields(d,i));h=[pad(k) for k,c in wv];c=[z for k,z in wv];F=[wedge(k,z) for k,z in zip(h,c)];J=[G['formcontract'](z,9) for z in c]
    fb=ewed(kb,hc.exceptional(o,ax)[bi][1]);_,_,csp=partner_seed(o,ax,rho);fy=ewed(ks,{m:v for m,v in csp.items() if wgt(m)==-1})
    Hpos=[topH(f,fb,2) for f in F];Hneg=[topH(f,fy,-2) for f in F]
    return kb,ks,h,c,F,J,fb,fy,Hpos,Hneg
def entry(z,m,A,B,C,U,V,raw=False):
    kb,ks,h,c,F,J,fb,fy,Hpos,Hneg=z
    px=momentum(kb,h[m],1);py=momentum(ks,h[m],1)
    if raw:
        xx=core(Hpos[m],px,F[A],F[B],fy,F[C],h[U],h[V])+core(Hpos[m],px,F[A],F[B],F[C],fy,h[U],h[V])
        yy=core(Hneg[m],py,F[A],F[B],fb,F[C],h[U],h[V])+core(Hneg[m],py,F[A],F[B],F[C],fb,h[U],h[V])
        return xx,yy
    wa=ivec(h[U],J[A]);wb=ivec(h[V],J[B])
    gg=sum(v*wa.get(1<<r.dual(a),0)*wb.get(1<<r.dual(b),0) for (a,b),v in Hpos[m].items())
    ic=ip(ivec(h[A],fy),ivec(h[B],F[C]))+ip(ivec(h[B],fy),ivec(h[A],F[C]))
    dx=4*gg*ic
    # Negative metric: both neutral open curvature inputs carry one dual vector. The f4 correction in these vectors drops against the common f4 in the remaining neutral strength.
    uu=onevec(wa);vv=onevec(wb)
    ic2=ip(ivec(uu,fb),ivec(vv,F[C]))+ip(ivec(vv,fb),ivec(uu,F[C]))
    gn=sum(v*h[A][r.dual(a)]*h[B][r.dual(b)] for (a,b),v in Hneg[m].items())
    return dx,4*gn*ic2
def check(i=37):
    d=json.loads((hc.HERE/'clebsch-regular-detector.json').read_bytes());rho=d['charged_recoil']['covector'];rng=Random(72109);sts=Counter()
    for o,a in ((0,0),(1,2),(0,2),(1,0)):
        z=data(d,i,rho,o,a);hits=0
        for _ in range(1200):
            args=[rng.randrange(9) for j in range(6)];x,y=entry(z,*args)
            if not (x or y) and sts['zeros']>=20:continue
            u,v=entry(z,*args,raw=True)
            if (x,y)!=(u,v):raise ArithmeticError((o,a,args,x,y,u,v))
            if x or y:hits+=1
            sts['positive']+=bool(x);sts['negative']+=bool(y);sts['zeros']+=not (x or y)
            if hits>=9:break
    print('direct mixed curvature-core tests',sts,flush=True)
if __name__=='__main__':check(*map(int,sys.argv[1:]))

