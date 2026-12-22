"""First toric variation of explicit finite double-Poisson backgrounds with a mixed area multiplier or incidence."""
from first_shear_orders import W,np,P,hc,Projection,pivots,inds,pairs,dual,sgn
from clebsch_jet_probe import Jets
from shear_dag import evaluate
from double_poisson_first_variation import B,N7,ix,fac,ifac
from time import monotonic
from itertools import product
import sys
I,J,C=np.array([(i,j,ix[tuple(v+w for v,w in zip(a,b))]) for i,a in enumerate(B[:N7]) for j,b in enumerate(B[:N7]) if sum(a)+sum(b)<=7],np.int64).T
EX=np.array(B[:N7],np.int64)
MODE=None
def mul(x,y):return np.bincount(C,weights=x[I]*y[J],minlength=N7).astype(np.int64)%P
def prodjet(x,y):return np.stack((mul(x[0],y[0]),(mul(x[0],y[1])+mul(x[1],y[0]))%P))
def exp(k):
    v=np.ones(N7,np.int64)
    for j in range(4):
        p=np.array([pow(int(k[j]),m,P) for m in range(8)],np.int64);v=v*p[EX[:,j]]%P
    return v*ifac[:N7]%P
def spec(s,rng,modes):
    out=[]
    for i in range(modes):
        p=int(rng.integers(2))
        if MODE is not None:p=int(i<MODE[s])
        x=int(rng.integers(1,P));k=np.zeros(4,np.int64);k[s]=p-x;k[2+s]=x
        w=int(rng.integers(1,P));out.append(w*np.stack((exp(k),p*exp(k+W)))%P)
    return out
def sample(it,m,n,kind):
    rng=np.random.default_rng(27409+179*it);a=spec(0,rng,m);b=spec(1,rng,n)
    s=sum(a)%P;t=sum(b)%P
    if 'inc' in kind:s=(s+prodjet(a[-1],t))%P
    if 'mix' in kind:t=(t+int(rng.integers(1,P))*prodjet(s,prodjet(t,t)))%P
    return np.stack((s,t))
def run(n,m,k,kind):
    A=[];Y=[];st=monotonic();pr=Projection(P)
    for i in range(0,n,12):
        S=np.array([sample(j,m,k,kind) for j in range(i,min(n,i+12))])
        T=[[{J:S[:,side,r,ix[tuple(J.count(l) for l in range(4))]]*fac[ix[tuple(J.count(l) for l in range(4))]]%P for d in range(1,8) for J in inds(d)} for r in range(2)] for side in range(2)]
        base=Jets((T[0][0],T[1][0]),P).raw
        u=Jets((T[0][1],T[1][0]),P).raw;v=Jets((T[0][0],T[1][1]),P).raw
        D=[np.stack((x%P,(y+z)%P)) for x,y,z in zip(base,u,v)];a,y=evaluate(D)
        A.append(a);Y.append(y*pow(80,-1,P)%P)
    A=np.concatenate(A,axis=1);Y=np.concatenate(Y,axis=1)
    for z,y,label in ((A[0],Y[0],'base'),(A[1],Y[1],'first'),(A.reshape(-1,787),Y.ravel(),'both')):
        b,u=pr.project(z);p=pivots(np.column_stack((b,u,y)),P)[0]
        print('mixed finite Fourier',kind,m,k,label,'rank',len(p),'separates',430 in p,'raw',len(pivots(z,P)[0]),'elapsed',round(monotonic()-st,1),flush=True)
if __name__=='__main__':
    n,m,k=map(int,sys.argv[1:4])
    kinds=sys.argv[4:]
    if kinds[0].isdigit():MODE=tuple(map(int,kinds[0]));kinds=kinds[1:]
    for kind in kinds:run(n,m,k,kind)



