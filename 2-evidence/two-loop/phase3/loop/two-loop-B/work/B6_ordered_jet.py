"""Ordered three-spectator Laurent extraction through a simple six-wave channel."""
from A0010_modjet import np,product,P
import A0010_modjet as F
from functools import cache
from itertools import combinations
def pre(v):return tuple(np.cumsum(v).tolist())
def delta(A,remaining,order):
    labels=[remaining[i] for i in A];soft=[x for x in labels if x>=3]
    if len(soft) in (0,3):take=order[-2:]
    else:
        if len(soft)==1:soft=[x for x in order if x not in soft]
        take=[max(soft,key=order.index)]
    return tuple(int(v in take) for v in order)
def layout(t,order,local,alpha,d):
    a=pre(alpha);ds=pre(d);cap=tuple(x+(t+2)*v for x,v in zip(a,ds))
    # Store the ordinary numerator in its sparse polynomial basis. The
    # prefix inequalities are the pullback of the three blown-up jet bounds.
    oo=[tuple(n[order.index(k)] for k in local) for n in product(*(range(h+1) for h in cap)) if all(v<=h for v,h in zip(pre(n),cap))]
    coords=[(h,*s) for h in range(t+1) for s in oo];lookup={p:i for i,p in enumerate(coords)}
    F.shape_=(t,*[max(n[k] for n in oo) for k in range(3)]);F.coords=coords;F.N=len(coords)
    F.unit=np.zeros(F.N,dtype=np.int64);F.unit[0]=1
    ids=[];js=[];offset=[];dots=[]
    for p in coords:
        offset.append(len(ids));ia=[];ib=[]
        for v in product(*(range(x+1) for x in p)):
            ia.append(lookup[v]);ib.append(lookup[tuple(x-y for x,y in zip(p,v))])
        ids+=ia;js+=ib;dots.append((np.asarray(ia,int),np.asarray(ib,int)))
    F.A=np.array(ids);F.B=np.array(js);F.ptr=np.array(offset);F.dots=dots
    return cap
def quotient(num,mass,alpha,d,spin,order,local):
    # m0=s^d u in toric variables. At t^h the quotient is
    # s^(-(h+1)d) times a regular series G_h. Only coefficients of
    # G_h below the final requested exponent are needed.
    D=pre(d);K=tuple(x+(spin+1)*y for x,y in zip(pre(alpha),D));shape=tuple(x+1 for x in K)
    n=np.zeros((spin+1,*shape),np.int64);mm=[{} for h in range(spin+1)];C=mass.v if isinstance(mass,F.Q) else F.const(mass).v
    for q,(h,*ns) in enumerate(F.coords):
        if h>spin:continue
        e=pre([ns[local.index(k)] for k in order])
        z=tuple(x+h*y for x,y in zip(e,D))
        if all(x<=k for x,k in zip(z,K)):n[(h,*z)]=int(num[q])%P
        v=int(C[q])%P
        if not v:continue
        shift=-1 if not h else h-1
        key=tuple(x+shift*y for x,y in zip(e,D))
        assert min(key)>=0,(e,D,h,'nonregular proposed wall chart')
        if all(x<=k for x,k in zip(key,K)):mm[h][key]=v
    o=(0,0,0)
    if not mm[0].get(o):raise ValueError('degenerate leading physical inner mass')
    inv=pow(mm[0].pop(o),-1,P);gg=np.zeros_like(n)
    for h in range(spin+1):
        for e in product(*(range(k+1) for k in K)):
            z=int(n[(h,*e)])
            for l in range(h+1):
                for idx,v in mm[l].items():
                    if all(i<=j for i,j in zip(idx,e)):
                        z-=v*int(gg[(h-l,*tuple(j-i for i,j in zip(idx,e)))])
            gg[(h,*e)]=z*inv%P
    return int(gg[(spin,*K)])
def check():
    saved=F.setring;order=[3,5,4];local=[3,4,5];a=(1,0,2);d=(0,0,1)
    layout(2,order,local,a,d);t,x,y,z=map(F.var,range(4));m=2*y+3*x+5*z+7*t
    body=(1+t+x+y*y+z)**5
    n=F.mul(body.v,m.v)
    idx=F.coords.index((2,1,2,0));want=int(body.v[idx])
    assert quotient(n,m,a,d,2,order,local)==want
    return F.N,want
if __name__=='__main__':print(check())

