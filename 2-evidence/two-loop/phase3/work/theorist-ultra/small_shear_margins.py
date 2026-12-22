"""All 405 base Fourier margins at quadratic common-shear order on one finite 2+3 spectrum."""
from first_shear_orders import np,P,W,pairs,dual,sgn,inds,evaluate,hc,Projection,pivots,pf,gz
from clebsch_upper_projection import inverse
from clebsch_fourier_margin import tables
from functools import cache
from itertools import product,combinations
from math import comb
from time import monotonic
import sys
PAIRS=[(j,k) for j in range(9) for k in range(9-j)]
MARG=[((8-i,i),(8-j-k,j,k)) for i in range(9) for j,k in PAIRS]
NODES=[(a,b,c) for a in range(9) for b,c in PAIRS]
@cache
def inv(p):
    A=np.array([[pow(a,i,p) for i in range(9)] for a in range(9)],np.int64)
    B=np.array([[pow(x,j,p)*pow(y,k,p)%p for j,k in PAIRS] for x,y in PAIRS],np.int64)
    return inverse(A,p),inverse(B,p)
def frame(fid,pattern):
    rng=np.random.default_rng(61703+139*fid);K=[[],[]];T=[[int(j<int(t)) for j in range(n)] for n,t in zip((2,3),pattern)]
    for side in range(2):
        chosen=set()
        for charge in T[side]:
            while True:
                x=int(rng.integers(-8,9))
                if x and (charge,x) not in chosen:break
            chosen.add((charge,x));k=np.zeros(4,np.int64);k[side]=charge-x;k[2+side]=x;K[side].append(k)
    return K,T
def pieces(K,T,R=2):
    coeff=[np.zeros((R+1,6,len(inds(d)),6),np.int64) for d in range(7)]
    for i,k in enumerate(K[0]):
        for j,l in enumerate(K[1]):
            a,b=T[0][i],T[1][j];phi=a*l-b*k
            for r in range(min(R,a+b)+1):
                v=comb(a+b,r);s=comb(a+b-1,r-1) if r else 0
                X=np.array([v*(k[x]*l[y]-k[y]*l[x])+s*(W[x]*phi[y]-W[y]*phi[x]) for x,y in pairs],np.int64)
                Y=np.zeros(6,np.int64);Y[dual]=sgn*X;p=k+l+r*W;h={():1}
                for d in range(7):
                    for I in inds(d):
                        if d:h[I]=h[I[:-1]]*int(p[I[-1]])
                    coeff[d][r,3*i+j]=np.array([h[I] for I in inds(d)],np.int64)[:,None]*Y
    return coeff
def nodeweights(nodes):
    return np.array([[1,b,c,a,a*b,a*c] for a,b,c in nodes],np.int64)
def interpolate(Z,p):
    u,v=inv(p);dim=Z.shape[-1];Z=Z.reshape(9,45,dim)
    return (v@(u@Z.reshape(9,-1)%p).reshape(9,45,dim)%p).reshape(405,dim)
def read(fid,pat):
    K,T=frame(fid,pat);F=pieces(K,T);data=[]
    for s in range(0,405,12):
        w=nodeweights(NODES[s:s+12]);raw=[(w@(z%P).reshape(3,6,-1)%P).reshape(3,len(w),len(inds(d)),6) for d,z in enumerate(F)]
        a,y=evaluate(raw);data.append(np.column_stack((a[2],y[2])))
    return interpolate(np.vstack(data),P)
def fastprice(m,n,T):
    num=0
    for t in tables(m,n):
        live=[(i,j) for i in range(2) for j in range(3) if t[i][j] and T[0][i]+T[1][j]]
        num+=len(live)*(len(live)-1)//2+sum(t[i][j]>=2 for i,j in live)+sum(T[0][i]+T[1][j]==2 for i,j in live)
    return num
def regular(m,n,K,T):
    h=np.array(m+n)@np.array(K[0]+K[1])+2*W
    i=next((i for i in range(4) if h[i]),None)
    if i is None:return False
    for a in product(*(range(k+1) for k in m)):
        d=sum(a)
        if d==0 or d==8:continue
        for b in product(*(range(k+1) for k in n)):
            if sum(b)!=d:continue
            x=np.array(a+b)@np.array(K[0]+K[1]);q=sum(t*k for t,k in zip(T[0]+T[1],a+b));total=sum(t*k for t,k in zip(T[0]+T[1],m+n))
            for r in range(max(0,2-total+q),min(2,q)+1):
                y=x+r*W
                if np.all(y*h[i]==h*y[i]):return False
    return True
def run(pattern,n,save):
    st=monotonic();pr=Projection(P);A=[];meta=[];N=[]
    for fid in range(n):
        z=read(fid,pattern);K,T=frame(fid,pattern);A.append(z.copy());keep=[]
        for i,(m,nn) in enumerate(MARG):
            if np.any(z[i]) and regular(m,nn,K,T):keep.append(i);meta.append((fid,i,fastprice(m,nn,T)))
        N.extend(z[keep]);b,u=pr.project(np.asarray(N)[:,:-1]);col=pivots(np.column_stack((b,u,np.asarray(N)[:,-1])),P)[0]
        print('pattern',pattern,'frame',fid,'regular nonzero',len(keep),'rank',len(col),'normalized',430 in col,'seconds',round(monotonic()-st,1),flush=True)
        if save:np.savez_compressed(hc.HERE/('small-shear-%d%d.npz'%pattern),binary=np.asarray(A,dtype=np.uint16),valid=np.array(meta,np.int64))
if __name__=='__main__':run(tuple(map(int,sys.argv[1])),int(sys.argv[2]),'--save' in sys.argv)

