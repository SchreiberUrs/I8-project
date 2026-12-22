"""Clebsch potentials from Hamiltonian symplectic jets, with an extra constant nondegenerate bivector Killing spinor."""
from clebsch_jet_probe import calc,inds,hc,np
from clebsch_upper_projection import Projection,pf,gz,pivots
from itertools import product
from functools import cache
from math import factorial,prod
from time import monotonic
import json,sys
P=1009
B=sorted([x for x in product(range(9),repeat=4) if sum(x)<=8],key=lambda x:(sum(x),x));index={v:i for i,v in enumerate(B)}
BH=[j for j,x in enumerate(B) if sum(x)>=3];N7=sum(sum(x)<=7 for x in B)
@cache
def operator():
    co=[];ids=[]
    for j in BH:
        a=B[j]
        for k,b in enumerate(B[:N7]):
            if sum(a)+sum(b)>9:break
            for q in range(2):
                p=2+q;w=a[q]*b[p]-a[p]*b[q]
                if w:
                    c=[x+y for x,y in zip(a,b)];c[q]-=1;c[p]-=1
                    ids.append([j,k,index[tuple(c)]]);co.append(w)
    i,k,c=np.array(ids,np.int64).T
    return i,k,c,np.array(co,np.int64)
def fg(n,first):
    rows=[{} for _ in range(2)];i,k,c,w=operator()
    for it in range(n):
        rng=np.random.default_rng(23867+193*(first+it));h=np.zeros(len(B),np.int64);h[BH]=rng.integers(-2,3,len(BH));coef=h[i]*w
        for q,target in enumerate(rows):
            z=np.zeros(N7,np.int64);e=[0]*4;e[q]=1;z[index[tuple(e)]]=1;f=z.copy()
            for r in range(1,7):
                new=np.zeros(N7,np.int64);np.add.at(new,c,coef*z[k]);z=new%P*pow(r,-1,P)%P;f+=z
            for d in range(1,8):
                for I in inds(d):
                    a=tuple(I.count(j) for j in range(4))
                    if it==0:target[I]=np.zeros(n,np.int64)
                    target[I][it]=int(f[index[a]])*prod(map(factorial,a))%P
    return tuple(rows)
def bracket_check(f,g):
    # Divided-power derivatives through degree six in the ordinary Poisson equation.
    from clebsch_jet_probe import cuts
    for d in range(7):
        for I in inds(d):
            v=sum(m*(f[tuple(sorted(X+(i,)))]*g[tuple(sorted(Y+(2+i,)))]-f[tuple(sorted(X+(2+i,)))]*g[tuple(sorted(Y+(i,)))])
                  for i in (0,1) for X,Y,m in cuts(I))
            assert not np.any(v%P),I
def run(n,save=False):
    rows=[];src=[];st=monotonic();pr=Projection(P)
    for j in range(0,n,12):
        pair=fg(min(12,n-j),j)
        if j==0:bracket_check(*pair)
        a,y=calc(pair,P);rows.append(a);src.extend(y)
        if (j+12)%60==0:print('Hamiltonian jets',j+12,'seconds',round(monotonic()-st,1),flush=True)
    a=np.vstack(rows);b,u=pr.project(a);mat=np.column_stack((b,u,src))
    if save:np.savez_compressed(hc.HERE/'lagrangian-clebsch-jets-1009.npz',binary=a,source=np.array(src,np.uint16))
    piv=pivots(mat,P)[0];print('normalized column independent',430 in piv,'all-rank',len(piv),'source nonzero',np.count_nonzero(src),'sample count',n,flush=True)
if __name__=='__main__':run(int(sys.argv[1]),'--save' in sys.argv)

