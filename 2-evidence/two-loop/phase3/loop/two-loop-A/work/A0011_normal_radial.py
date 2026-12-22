"""Compute a perpendicular marked residue as a soft radial Laurent series.
The Gram and pair little rotations live in F_p(u); bounded jets are used only after clearing valuations."""
from A0011_normal_symbol import *
from A0011_velocity_source import make,cut
from A0011_global_normal import raw7,flip,mp,push,Rrows,GEN
from A0011_folded_B1 import central,F,pa,pb
from collections import Counter,defaultdict
from functools import cache
from itertools import combinations
from math import factorial,comb,prod
from contextlib import redirect_stdout
from io import StringIO
G=make(geo,[('return M,z','return M,z,B,src,v,w,u,m0')],{})
U=R(nmod_poly([0,1],P))
def analytic(cs,j,i,th,ud,origin=0):
    sc=[(U+origin)*c for c in cs];M,z,B,src,v,w,u,m0=G(sc,j,i,th,ud)
    t=sc[j-3];s=sc[i-3] if i>=3 else R(1);em=B[i].copy();em[:,1]=em[:,1]/s
    beta,k0,k1=solve3(np.column_stack((v,em)),w+u*z)
    c=np.array([0,1/k0],object) if i<3 and k0.val()==0 else np.array([-1/k1,0],object)
    a=em@np.array([k0,k1],object);b=em@c;other=[k for k in range(7) if k not in (i,j)]
    L=np.column_stack((a,b*s-v*t,*[B[k] for k in other]));assert not np.any(L@cut.JL@L.T)
    gg=np.eye(14,dtype=int).astype(object)
    gg[2*j:2*j+2,2*j:2*j+2]=[[-beta,-t],[1/t,0]]
    gg[2*i:2*i+2,2*i:2*i+2]=[[k0,s*c[0]],[k1/s,c[1]]]
    h=np.zeros(14,object);h[2*j]=1;h[2*i]=-1;X=np.zeros((14,12),object);X[2*j,0]=1;X[2*j+1,1]=X[2*i+1,1]=1
    for k,l in enumerate(other):X[2*l:2*l+2,2*k+2:2*k+4]=np.eye(2,dtype=int)
    Z=np.column_stack((gg@h,gg@X));lo=[max(0,-min(R(v).val() for v in r)) for r in Z]
    for k,p in enumerate(lo):Z[k]=Z[k]*U**p
    cf=-(t*s*(v@O@b))**2/m0*t**2*s**3
    return L,Z,lo,M,cf
@cache
def changed_rows(j,positions):
    r=Counter(Rrows(0,j));push(r,Rrows(3,j),-1);r=mp(r);plans=[]
    for a,b in positions:
        m=Counter()
        for k,c in r.items():
            w=raw7(k)
            for f in (0,2):
                for add,x,y,sg in ((True,14*f+b,14*(f+1)+(a^1),1 if a&1 else -1),(False,14*f+a,14*(f+1)+(b^1),1 if b&1 else -1)):
                    q=flip(w,x,y,add)
                    if q is None:continue
                    z,s=q;ws=tuple(sorted(z>>(14*f)&16383 for f in range(4)))
                    if all(h.bit_count()==7 for h in ws):m[ws]+=c*s*sg
        plans.append(mp(m))
    ws=sorted(set().union(*plans));ix={k:n for n,k in enumerate(ws)};A=np.zeros((len(plans),len(ws)),np.int64)
    for e,d in enumerate(plans):
        for k,v in d.items():A[e,ix[k]]=v
    return ws,A
@cache
def wedge_data(n):
    low=list(combinations(range(14),n-1));ix={q:i for i,q in enumerate(low)};hi=list(combinations(range(14),n))
    return np.array([[ix[s[:j]+s[j+1:]] for j in range(n)] for s in hi]),np.array(hi),np.array([(-1)**(n-1-j) for j in range(n)])
def minors(D):
    def add(old,col,n):
        prev,inds,sg=wedge_data(n);return (F.mul(old[:,prev],D[:,inds,col])*sg).sum(axis=2)%P
    a=F.unit[:,None]
    for k in range(5):a=add(a,k,k+1)
    v=[add(a,h+5,6) for h in range(4)]
    return np.stack([add(v[a],b+5,7) for a,b in cut.AB],axis=-1)
@cache
def mixplan(ws,lo):
    table={sum(1<<k for k in q):i for i,q in enumerate(combinations(range(14),7))}
    codes=np.array([[table[k] for k in s] for s in ws],np.int64)
    drops=np.array([sum(x*sum((m>>i)&1 for m in v) for i,x in enumerate(lo) if x) for v in ws],np.int64)
    return codes,drops
def fit(j,i,cs,th,d,q,debug=False,origin=0):
    L,Z,lo,M,fac=analytic(cs,j,i,th,d,origin);ind=np.flatnonzero(np.array([bool(v) for v in M.flat]));loc=tuple((int(h//14),int(h%14)) for h in ind)
    ws,A=changed_rows(j,loc);ws=tuple(ws);codes,drop=mixplan(ws,tuple(lo))
    vals=[R(M[a,b])*fac*(-3) for a,b in loc];base=min(v.val() for v in vals)-max(drop)
    if base>q:return dict(least=int(base),target=q,coeffs=[],words=len(ws)) if debug else [0,0]
    N=int(q-base)
    F.setring((N,))
    def jet(x):
        x=R(x);assert x.val()>=0
        return F.Q(np.array(x.coeff(0,N),np.int64))
    ll=np.vectorize(jet,otypes=[object])(L);Z=np.vectorize(jet,otypes=[object])(Z)
    rr,k=F.dar(ll,cut.JL);X=Z[:,1:];D=F.pack(np.column_stack((Z[:,0],X@cut.JL@ll.T,X@k)))
    V=minors(D);wt=np.zeros((F.N,len(ws)),np.int64)
    for s in set(drop):
        ids=np.flatnonzero(drop==s);wc=np.array([v.coeff(int(base+s),int(q+s)) for v in vals],np.int64).T
        wt[:,ids]=(wc@A[:,ids])%P
    W0=np.zeros((F.N,21,21),np.int64)
    for begin in range(0,len(ws),320):
        sl=slice(begin,begin+320)
        def p(x,y):
            a,b=V[:,codes[sl,x]],V[:,codes[sl,y]]
            return ((F.mul(a[:,:,pa],b[:,:,pb])+F.mul(a[:,:,pb],b[:,:,pa]))%P*((P+1)//2))%P
        u=p(0,1);v=p(2,3)
        W0=(W0+F.mm(F.mul(u,wt[:,sl,None]).transpose(0,2,1),v))%P
    W0=W0.reshape(F.N,-1)
    H=central.fast(central.covariants(ll,rr));value=F.mul(W0[:,None,:],H).sum(axis=-1)%P
    assert not np.any(value[:max(0,-int(base))]),(base,value)
    return dict(least=int(base),target=q,coeffs=value.tolist(),words=len(ws)) if debug else value[-1].tolist()
if __name__=='__main__':
    import sys
    controls();j,i=map(int,sys.argv[1:3]);q=1+sum(3-k+(k==1) for ix,k in enumerate((1,3,3,2),3) if ix!=j)+3*(i>=3)
    finite='--finite' in sys.argv
    from A0011_higher_blocks import choices
    th,d=choices(j)[0];assert th==1
    out=fit(j,i,(2,3,5,7),th,tuple(d),0 if finite else q,True,int(finite))
    out.update(mark=j,emitter=i,theta=th,direction=d,origin=int(finite),prime=P)
    print(json.dumps(out,indent=1))
