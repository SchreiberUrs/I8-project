"""Six-charge ideal membership for two hard G factors. Exact modular evaluation flags."""
from B5_soft_top_pair_basis import *
from B5_soft_harden_top import contract
from math import factorial
def mm(X,Y):
    assert X.shape[-1]*P**2<2**51
    return np.rint((X%P).astype(float)@(Y%P).astype(float)).astype(np.int64)%P
@cache
def shear(t,p):
    z=np.zeros((256,len(masks(8,p))),np.int64);a=eye(len(masks(8,p)));d=p;n=0
    while d>=0:
        z[masks(8,d)]=a*pow(factorial(n),-1,P)%P
        if d<2 or not any(t):break
        A=sum(-c*contract(d,i) for i,c in enumerate(t) if c)
        a=A@a%P;d-=2;n+=1
    return z
def shift(z):
    # Twice the invariant vector metric. A common per-vector scale is absorbed
    # by the independent degree-b coefficient bases.
    return tuple([*z[3:6],*z[:3],2*z[6]])
@cache
def rows():
    ws=np.array([sum((W[i] for i in range(8) if k>>i&1),np.zeros(3,int)) for k in range(256)])
    return [(a,b) for a in range(256) for b in range(256) if not np.any((ws[a]+ws[b])[1:]) and (a.bit_count()+b.bit_count())%2==0]
@cache
def collinks(I):
    inp=[];out=[];s=[]
    for n,(a,b) in enumerate(rows()):
        if I&~(a|b):continue
        J=I
        while True:
            R=I^J
            if not (J&~a or R&~b):
                h=a^J;k=b^R
                s.append(sg(J,R)*sg(J,h)*sg(R,k)*(-1)**(R.bit_count()*h.bit_count()))
                out.append(n);inp.append(h*256+k)
            if not J:break
            J=(J-1)&I
    return np.array(out,int),np.array(inp,int),np.array(s,np.int64)
def matrix(ts,v1,v2):
    out=np.zeros((len(rows()),ts.n),np.int64);b,p,t,q=ts.obj.keys
    L=shear(v1,p);R=shear(v2,q);d=ts.n
    for I,X in zip(masks(8,6),ts.evaluated(shift(v1),shift(v2))):
        if not np.any(X):continue
        a=mm(L,X.reshape(len(X),-1)).reshape(256,X.shape[1],d)
        a=mm(R,a.transpose(1,0,2).reshape(X.shape[1],-1)).reshape(256,256,d).transpose(1,0,2).reshape(-1,d)
        rs,ii,sgs=collinks(I);np.add.at(out,rs,sgs[:,None]*a[ii])
    return out%P
def run(n=2):
    tensors=[Tensors(k) for k in families()];N=sum(t.n for t in tensors)
    print('width,rows',N,len(rows()),flush=True)
    rankrows=np.zeros((0,N+1),np.int64)
    flags=[(1,2,1),(2,1,3),(3,4,2),(1,1,2),(2,3,4)] if n<=5 else [(1,b,c) for b in range(6) for c in range(6-b)]
    for v,w,u in flags[:n]:
        a=(0,0,0,0,0,0,v);b=(u,0,0,u,0,0,w)
        M=np.column_stack([matrix(t,a,b) for t in tensors]+[np.array([int(r==(255,255)) for r in rows()],np.int64)])
        for j in range(0,len(M),128):rankrows=rr(np.vstack((rankrows,M[j:j+128])),P)[0]
        _,c,_=rr(rankrows,P)
        print('flag',v,w,u,'rank',len(c),'target independent',N in c,flush=True)
    if N not in c:
        # One modular particular solution, used only for conjecture formation until certified.
        R,cs,_=rr(rankrows,P)
        co=np.zeros(N,np.int64);co[cs]=R[:,-1]
        print('candidate nonzero',[(i,int(x)) for i,x in enumerate(co) if x],flush=True)
    return rankrows
if __name__=='__main__':run()


