"""Independently verify an integral operator identity putting G1 G2 in the 21 six-charge ideal."""
import os
os.environ['I8_TATE_PRIME']='1000003'
from B5_soft_top_pair_rank import *
from B5_soft_tate_rational import recon
from fractions import Fraction
from math import lcm
def setup(f):
    R=np.load(f);U,cs,_=rr(R,P);assert R.shape[1]-1 not in cs
    co=np.zeros(R.shape[1]-1,np.int64);co[cs]=U[:,-1]
    data=[];begin=0;den=1
    for key in families():
        t=Tensors(key);cc=co[begin:begin+t.n];begin+=t.n
        if not np.any(cc):continue
        arr=[]
        for el in t.data:
            if el is None:arr.append(None);continue
            ids,m=el;y=m@cc%P;vals={int(k):recon(int(k)) for k in np.unique(y)}
            den=lcm(den,*(v.denominator for v in vals.values()))
            arr.append((ids,y,vals))
        data.append((t.obj,arr))
    assert den<10**12,('reconstruction denominator',den)
    out=[]
    for ob,arr in data:
        cols=[]
        for el in arr:
            if el is None:cols.append(None);continue
            ids,y,vals=el;z=np.zeros(len(y),np.int64)
            for k,v in vals.items():z[y==k]=int(den*v)
            cols.append(z)
        out.append((ob,cols))
    print('common denominator',den,'active families',len(out),flush=True)
    return den,out
def verify_tensors(data):
    a6,_,w=extops(6);miss=mod('large',0).C
    for ob,cols in data:
        def get(i):
            a=tuple(-w[i])
            return cols[i] if cols[i] is not None else np.zeros(len(ob.ids(a)[0]),np.int64)
        for i in range(28):
            a=tuple(-w[i]);v=get(i)
            for o in range(6):
                n,(r,c,s)=ob.links(a,o);total=np.zeros(n,np.int64)
                if len(c):np.add.at(total,r,s*v[c])
                for j in np.flatnonzero(a6[o,i]):total+=int(a6[o,i,j])*get(j)
                assert not np.any(total),('covariance',ob.keys,i,o)
        for vec0 in miss.T:
            assert not np.any(sum(int(vec0[i])*get(i) for i in np.flatnonzero(vec0))),('ideal membership',ob.keys)
def zmul(A,B):
    M=int(np.abs(A).max(initial=0))*int(np.abs(B).max(initial=0))*A.shape[1]
    if M<2**52:return np.rint(A.astype(float)@B.astype(float)).astype(np.int64)
    if M<2**62:return A@B
    C=A.astype(object)@B.astype(object)
    assert max(map(abs,C.flat),default=0)<2**62
    return np.asarray(C,np.int64)
@cache
def zshear(v,p):
    out=np.zeros((256,len(masks(8,p))),np.int64);X=eye(out.shape[1]);j=p;n=0
    while True:
        out[masks(8,j)]=X
        if j<2 or not any(v):break
        E=sum(-a*contract(j,i) for i,a in enumerate(v) if a)
        Y=zmul(E,X);n+=1;assert not np.any(Y%n);X=Y//n;j-=2
    return out
def check_flag(data,den,a,b,c):
    u=(0,0,0,0,0,0,a);v=(c,0,0,c,0,0,b)
    h=shift(u);k=shift(v);out=np.zeros(len(rows()),dtype=object);w=extops(6)[2]
    for ob,cols in data:
        d,p,e,q=ob.keys
        f=np.array([prod(h[i] for i in t) for t in vec(d).ts],np.int64)
        g=np.array([prod(k[i] for i in t) for t in vec(e).ts],np.int64)
        L=zshear(u,p);R=zshear(v,q)
        for j,z in enumerate(cols):
            if z is None or not np.any(z):continue
            _,ar=ob.ids(tuple(-w[j]));i,r,n,s=ar.T
            X=np.zeros((L.shape[1],R.shape[1]),np.int64)
            np.add.at(X,(r,s),f[i]*g[n]*z)
            Y=zmul(zmul(L,X),R.T).ravel()
            rr0,ii,sign=collinks(masks(8,6)[j]);np.add.at(out,rr0,sign*Y[ii])
    target=np.asarray([den if t==(255,255) else 0 for t in rows()],dtype=object)
    assert np.array_equal(out,target),('polynomial identity',a,b,c,[(i,o) for i,o in enumerate(out-target) if o][:3])
def run(f='B5-two-hard-fast-million.npy'):
    den,data=setup(f);verify_tensors(data)
    for b in range(6):
        for c in range(6-b):check_flag(data,den,1,b,c)
    print('verified rational six-charge identity on 21 interpolation flags, all output components',flush=True)
if __name__=='__main__':run()
