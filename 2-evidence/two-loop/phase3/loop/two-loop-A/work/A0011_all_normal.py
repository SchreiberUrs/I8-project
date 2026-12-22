"""All five exterior degrees of the six-dimensional normal contact.
The central h0,h1 computation and the all-nine Bose orbit are independent."""
from A0011_normal_radial import *
from A0011_velocity_native import setup,one,signed
from A0010_allpull import V as body
from itertools import combinations_with_replacement
from flint import fmpq
@cache
def plans(b):
    return make(changed_rows.__wrapped__,[('h.bit_count()==7','h.bit_count()==5+sector')],dict(sector=b))
@cache
def bysector(b,j,loc):return plans(b)(j,loc)
@cache
def codemap(ws,lo,b):
    table={sum(1<<k for k in q):i for i,q in enumerate(combinations(range(14),5+b))}
    codes=np.array([[table[k] for k in s] for s in ws],np.int64)
    drops=np.array([sum(x*sum((m>>i)&1 for m in v) for i,x in enumerate(lo) if x) for v in ws],np.int64)
    return codes,drops
def minors_all(D):
    def add(old,col,n):
        prev,inds,sg=wedge_data(n);return (F.mul(old[:,prev],D[:,inds,col])*sg).sum(axis=2)%P
    a=F.unit[:,None]
    for k in range(5):a=add(a,k,k+1)
    d={():a};out=[]
    for b in range(5):
        if b:d={s:add(d[s[:-1]],s[-1]+5,5+b) for s in combinations(range(4),b)}
        v=np.stack(list(d.values()),axis=-1)
        if b==3:v=(v[:,:,::-1]*np.array([1,-1,1,-1]))@np.array(body.J.K.JR,np.int64)%P
        out.append(v)
    return out
def orbit(ll,rr,weights,cap):
    from A0011_velocity_native import J
    contract=setup();cs=F.coords;lk={x:i for i,x in enumerate(cs)}
    hits=[k for n,k in enumerate(cs) if all(i<=j for i,j in zip(k,cap)) and any(np.any(w[n]) for w in weights if w is not None)]
    if not hits:return [0]*9
    lo=tuple(map(min,zip(*hits)));small=tuple(a-b for a,b in zip(cap,lo));J.setring(small)
    ids=[lk[k] for k in J.coords];wi=[lk[tuple(a+b for a,b in zip(k,lo))] for k in J.coords]
    def cv(A):
        return np.array([J.Q(tuple(fmpq(signed(F.const(x).v[h])) for h in ids)) for x in A.flat],object).reshape(A.shape)
    ws=[((w[wi]+P//2)%P-P//2).astype(object) if w is not None and np.any(w[wi]) else None for w in weights]
    with redirect_stdout(StringIO()):r=contract(cv(ll),cv(rr),[(small,ws,[1]*3)])[0]
    return [int(v.p)*pow(int(v.q),-1,P)%P for v in r]
def calc(j,i,cs,th,d,q,origin=0):
    L,Z,lo,M,fac=analytic(cs,j,i,th,d,origin);loc=tuple((a,b) for a,b in np.ndindex(M.shape) if M[a,b])
    vals=[R(M[a,b])*fac*(-3) for a,b in loc];parts=[]
    for b in range(5):
        ws,A=bysector(b,j,loc)
        if not ws:continue
        codes,drop=codemap(tuple(ws),tuple(lo),b)
        parts.append((b,A,codes,drop))
    base=int(min(v.val() for v in vals)-max(max(p[-1]) for p in parts))
    if base>q:return [0]*9
    N=q-base;F.setring((N,))
    def jet(x):
        x=R(x);assert x.val()>=0;return F.Q(np.array(x.coeff(0,N),np.int64))
    ll=np.vectorize(jet,otypes=[object])(L);zz=np.vectorize(jet,otypes=[object])(Z)
    rr,k=F.dar(ll,cut.JL);X=zz[:,1:];D=F.pack(np.column_stack((zz[:,0],X@cut.JL@ll.T,X@k)))
    V=minors_all(D);weights=[np.zeros((F.N,m),np.int64) for m in (1,100,441)]
    for b,A,codes,drop in parts:
        vv=V[b];pp,qq=np.array(list(combinations_with_replacement(range(vv.shape[-1]),2))).T
        wt=np.zeros((F.N,len(codes)),np.int64)
        for s in set(drop):
            ids=np.flatnonzero(drop==s);wc=np.array([v.coeff(int(base+s),int(q+s)) for v in vals],np.int64).T
            wt[:,ids]=wc@A[:,ids]%P
        c=min(b,4-b)
        for begin in range(0,len(codes),400):
            sl=slice(begin,begin+400)
            def pair(x,y):
                a=vv[:,codes[sl,x]];z=vv[:,codes[sl,y]]
                return ((F.mul(a[:,:,pp],z[:,:,qq])+F.mul(a[:,:,qq],z[:,:,pp]))%P*((P+1)//2))%P
            l,r=pair(0,1),pair(2,3)
            v=F.mm(F.mul(l,wt[:,sl,None]).transpose(0,2,1),r).reshape(F.N,-1)
            weights[c]=(weights[c]+v)%P
    return orbit(ll,rr,weights,(N,))
if __name__=='__main__':
    import sys
    from A0011_higher_blocks import read
    controls();j,i=map(int,sys.argv[1:3]);sc=(2,3,5,7);d=(2,3,-1,4);vals=calc(j,i,sc,1,d,0,1)
    if (j,i)==(6,0):assert vals[:2]==read(W/'A0011-normal-finite-6-0.json')['coeffs'][0]
    print(json.dumps(dict(finite=vals,mark=j,emitter=i,prime=P,source=digest(Path(__file__))),indent=1))
