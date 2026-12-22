"""Split Spin7 models of the dual finite quotients in the four-soft Tate calculation."""
from functools import cache
from itertools import combinations,product
import numpy as np
import B5_sixplane_11_sizes
from geometric_trace_map import rr
import os
P=int(os.environ.get('I8_TATE_PRIME','1009'))
def sg(a,b):
    return (-1)**sum((b&((1<<i)-1)).bit_count() for i in range(8) if a>>i&1)
@cache
def masks(n,d):
    return [sum(1<<i for i in z) for z in combinations(range(n),d)] if 0<=d<=n else []
def eye(n):return np.eye(n,dtype=np.int64)
W=np.array([[1 if m>>i&1 else -1 for i in range(3)] for m in range(8)])
Vwt=np.array([[2*int(i==j) for j in range(3)] for i in range(3)]+[[-2*int(i==j) for j in range(3)] for i in range(3)]+[[0,0,0]])
w=np.zeros((3,8,8),np.int64)
for j,m in product(range(3),range(8)):
    if not m>>j&1:w[j,m|(1<<j),m]=sg(1<<j,m)
ct=w.transpose(0,2,1)
Z=np.diag([(-1)**m.bit_count() for m in range(8)])
B=np.zeros((8,8),np.int64)
for m in range(8):
    j=m.bit_count();B[m,7^m]=(-1)**(j*(j+1)//2)*sg(m,7^m)
assert np.array_equal(B.T,B) and np.array_equal(B@B,eye(8))
G=np.array([*w,*ct,Z]);om=G@B
assert np.array_equal(om,-om.transpose(0,2,1))
sops=np.array([w[0]@ct[1],w[1]@ct[2],w[2]@Z,w[1]@ct[0],w[2]@ct[1],Z@ct[2]])
vops=[]
for a in sops:
    cols=[]
    for g in G:
        h=a@g-g@a
        co=[h[1,0],h[2,0],h[4,0],h[0,1],h[0,2],h[0,4],h[0,0]]
        assert np.array_equal(np.tensordot(co,G,1),h)
        cols.append(co)
    vops.append(np.array(cols).T)
vops=np.array(vops)
O=np.array([[h[i,j] for i,j in combinations(range(8),2)] for h in om])
def wedge(a,na,b,nb):
    out={k:0 for k in masks(8,na+nb)}
    for m,x in zip(masks(8,na),a):
        if x:
            for l,y in zip(masks(8,nb),b):
                if y and not m&l:out[l|m]+=int(x)*int(y)*sg(m,l)
    return np.array(list(out.values()),np.int64)
@cache
def extops(j):
    mm=masks(8,j);ids={m:i for i,m in enumerate(mm)}
    ops=np.zeros((6,len(mm),len(mm)),np.int64);d=np.zeros((8,len(masks(8,j-1)),len(mm)),np.int64)
    lo={m:i for i,m in enumerate(masks(8,j-1))}
    for col,m in enumerate(mm):
        for k in range(8):
            if not m>>k&1:continue
            n=m^(1<<k);a=sg(1<<k,n);d[:,lo[n],col]+=a*B[:,k]
            for h in range(8):
                if not n>>h&1:ops[:,ids[n|(1<<h)],col]+=a*sg(1<<h,n)*sops[:,h,k]
    weights=np.array([sum((W[k] for k in range(8) if m>>k&1),np.zeros(3,int)) for m in mm],dtype=np.int64).reshape(-1,3)
    return ops,d,weights
def inv(a):
    z,js,_=rr(np.column_stack((a,eye(len(a)))),P)
    assert js[:len(a)]==list(range(len(a)))
    return z[:,len(a):]%P
def packed(blocks):
    # block diagonal in each of the first axes, including rectangular blocks
    k=blocks[0].shape[0];n=sum(b.shape[1] for b in blocks);m=sum(b.shape[2] for b in blocks)
    ans=np.zeros((k,n,m),np.int64);h=t=0
    for b in blocks:
        ans[:,h:h+b.shape[1],t:t+b.shape[2]]=b;h+=b.shape[1];t+=b.shape[2]
    return ans
class Module:
    def __init__(self,kind,d):
        self.kind=kind;self.d=d
        j={'zero':0,'small':2,'mid':4,'large':6,'extra':2}[kind]-d
        a,delta,weights=extops(j)
        if kind=='extra':
            v=np.array([np.kron(f,eye(a.shape[1]))+np.kron(eye(7),g) for f,g in zip(vops,a)])
            z,dz,wz=extops(j+2)
            a=packed([v,z]);delta=packed([np.array([np.kron(eye(7),dd) for dd in delta]),dz])
            weights=np.row_stack(((Vwt[:,None,:]+weights[None,:,:]).reshape(-1,3),wz))
        raw=len(weights)
        if kind=='large' and d==0:
            c8=extops(8)[1];c7=extops(7)[1]
            star=np.column_stack([(c7[i]@c8[j])[:,0] for i,j in combinations(range(8),2)])
            cols=star@O.T
        elif kind=='small' and d==0:cols=O.T
        elif kind in ('mid','extra') and d==0:
            data=[]
            for i in range(7):
                for j0 in range(i,7):
                    z=wedge(O[i],2,O[j0],2)
                    if kind=='extra':
                        v=np.zeros((7,28),np.int64);v[i]+=O[j0];v[j0]+=O[i];z=np.r_[v.ravel(),z]
                    data.append(z)
            cols=np.array(data).T
        elif kind=='extra' and d==1:
            data=[]
            for i,j0 in product(range(7),range(8)):
                v=np.zeros((7,8),np.int64);v[i,j0]=1
                data.append(np.r_[v.ravel(),wedge(O[i],2,eye(8)[j0],1)])
            cols=np.array(data).T
        else:cols=eye(raw)
        _,js,rs=rr(cols,P) if raw else (None,[],[])
        assert len(js)==cols.shape[1]
        self.C=cols[:,js];self.rows=rs
        self.back=inv(self.C[rs]) if raw else np.empty((0,0),np.int64)
        self.weights=np.asarray([weights[np.flatnonzero(v)[0]] for v in self.C.T],int).reshape(-1,3)
        for v,wt in zip(self.C.T,self.weights):assert np.all(weights[np.flatnonzero(v)]==wt)
        self.A=np.array([self.extract(k@self.C) for k in a])
        self.rawD=delta
    def extract(self,cols):
        z=self.back@cols[self.rows]%P
        assert not np.any((self.C@z-cols)%P)
        return z
@cache
def mod(kind,d):return Module(kind,d)
@cache
def diff(kind,d):
    a,b=mod(kind,d),mod(kind,d+1)
    return np.array([b.extract(q@a.C) for q in a.rawD])
def check():
    for kind in ('small','mid','extra'):
        row=[mod(kind,d) for d in range(4)]
        print(kind,[len(a.weights) for a in row])
        for d in range(3):
            f=diff(kind,d)
            if d:
                g=diff(kind,d-1)
                assert all(not np.any((a@b+c@e)%P) for a,c,e,b in zip(f,f[::-1],g,g[::-1]))
if __name__=='__main__':check()



