"""Fold the joined-leg opposite-chiral rotation onto the two original legs before sewing.
A global normal test is thus an ordinary five-plane test with pairs of exterior bits changed."""
from A0011_folded_B1 import *
from A0011_folded_local import sign,rawlegs,push,mp
from A0011_normal_root_map import align,parts,rev,little,physical,du,O,vol,Q,np,pf,momentum,Scalars
from A0011_quintic_covariant import T
from A0011_little_operator import GEN,op
from itertools import combinations
from functools import cache
def flip(k,a,b,create):
    x=1<<a;y=1<<b
    if create:
        if k&(x|y):return None
        return k|x|y,(-1)**((k%y).bit_count()+((k|y)%x).bit_count())
    if (k&(x|y))!=x|y:return None
    return k^x^y,(-1)**((k%x).bit_count()+((k^x)%y).bit_count())
def action(k,d,M):
    z=Counter()
    for a,b,v in M:
        for f in (0,2):
            for create,x,y,sg in [(True,f*d+b,(f+1)*d+(a^1),1 if a&1 else -1),
                    (False,f*d+a,(f+1)*d+(b^1),1 if b&1 else -1)]:
                q=flip(k,x,y,create)
                if q is not None:
                    n,s=q;z[n]+=s*sg*v
    return mp(z)
def matrices(j,i,sc,th,ud):
    plus,minus,z=physical(j,i,sc,th,ud);gs,C,tri=align(plus[j],plus[i]);gm,cm,trm=align(minus[j],minus[i])
    G=np.eye(14,dtype=int).astype(object);dG=G*0;gg=G.copy();X=np.zeros((14,12),object);h=np.zeros(14,object)
    for k,g in zip((j,i),gs):
        ix=slice(2*k,2*k+2);g0,dg=parts(g);G[ix,ix]=g0;dG[ix,ix]=dg;gg[ix,ix]=rev(g0)
        X[2*k,0]=Q(1,2);X[2*k+1,1]=1
    h[2*j]=1;h[2*i]=-1;other=[k for k in range(7) if k not in (j,i)];dd=[C,*[plus[k] for k in other]]
    L=np.column_stack([parts(b)[0] for b in dd]);K=np.zeros((12,12),object)
    for n,D in enumerate(dd):
        q=slice(2*n,2*n+2);K[q,q]=-little(*parts(D))
        if n:
            lab=other[n-1];X[2*lab:2*lab+2,q]=np.eye(2,dtype=int)
    J6,J7=T.little(6),T.little(7);adj=-J6@X.T@J7
    assert np.array_equal(adj@X,np.eye(12)) and not np.any(adj@h)
    M=(dG+G@X@K@adj)@gg;assert not np.any(M.T@J7+J7@M)
    assert np.array_equal(M@G@X,dG@X+G@X@K) and np.array_equal(M@G@h,dG@h)
    s,a,b=tri;sm=O.T@trm[0];ix=next(k for k,x in enumerate(sm) if du(x).a)
    kap=vol(s,a,b)[ix]/sm[ix];scalar=-kap*kap
    _,base=data(rays(),central.XI,sc,0,Q(0),Scalars);m0=pf(momentum(base[j])+momentum(base[i]))
    return L,G@h,G@X,[(a,b,red(M[a,b])) for a,b in np.ndindex(M.shape) if M[a,b]],red(du(scalar).a/m0),red(du(scalar).b/m0)
def raw7(k):
    return sum((((k>>(8*f)&255)<<6)|37)<<(14*f) for f in range(4))
def pack(rows,M):
    base=Counter();diff=Counter()
    for k,c in rows.items():
        w=raw7(k);base[w]+=c
        for n,v in action(w,14,M).items():diff[n]+=c*v
    def collapse(d):
        z=Counter()
        for k,v in mp(d).items():
            words=tuple(sorted(k>>(14*f)&16383 for f in range(4)));ns=[x.bit_count() for x in words]
            if len(set(ns))==1 and 5<=ns[0]<=9:z[words]+=v
        return mp(z)
    return collapse(base),collapse(diff)
def evaluate7(L,h,X,sources):
    F.setring((0,));ll=np.array([F.const(x) for x in L.flat],object).reshape(L.shape);R,K=F.dar(ll,cut.JL)
    xm=np.array([F.const(x) for x in X.flat],object).reshape(X.shape)
    h=np.array([F.const(x) for x in h],object)
    D=F.pack(np.column_stack((h,xm@cut.JL@ll.T,xm@K)))[0]
    H=central.fast(central.covariants(ll,R))[0].reshape(2,21,21)
    @cache
    def v(m):
        ix=[k for k in range(14) if m>>k&1];assert len(ix)==7
        return np.array([int(nmod_mat(D[np.ix_(ix,[0,1,2,3,4,5+a,5+b])].tolist(),P).det()) for a,b in cut.AB],np.int64)
    @cache
    def pair(a,b):
        x,y=v(a),v(b);return (x[pa]*y[pb]+x[pb]*y[pa])%P*((P+1)//2)%P
    ret=[]
    for z in sources:
        pts=[(ws,c) for ws,c in z.items() if ws[0].bit_count()==7]
        if not pts:ret.append([0,0]);continue
        a=np.stack([pair(*ws[:2]) for ws,c in pts]);b=np.stack([pair(*ws[2:]) for ws,c in pts]);c=np.array([v for w,v in pts],np.int64)
        ret.append([int((np.sum((a@h%P)*b,axis=1)%P)@c%P) for h in H])
    return ret
def root(j,i,rows,sc,th,ud):
    L,h,X,M,cf,dcf=matrices(j,i,sc,th,ud);a,b=pack(rows,M)
    f,g=evaluate7(L,h,X,[a,b])
    return [cf*q%P for q in f],[(cf*y+dcf*x)%P for x,y in zip(f,g)]
def test():
    for m in range(256):
        for K in GEN:
            entries=[(a,b,K[a][b]) for a,b in np.ndindex(2,2) if K[a][b]]
            assert action(m,2,entries)=={n:red(v) for n,v in op(m,K).items()}
    r={};sc=list(map(Q,(2,3,5,7)));j,i=6,0;d=(2,3,-1,4)
    z=Counter(Rrows(0,j));push(z,Rrows(3,j),-1)
    for name,ds in [('y',Rrows('y',j)),('z0-z3',mp(z))]:
        sub=dict(list(sorted(ds.items()))[::83][:35])
        L,a,b=aggregate(sub,j,i,sc,1,d);u=evaluate(L,[a,b]);v=root(j,i,sub,sc,1,d)
        assert u==list(v),(name,u,v);r[name]=u
    return dict(local_checks=768,independent_partial_sources=r)
if __name__=='__main__':print(json.dumps(test(),indent=1))
