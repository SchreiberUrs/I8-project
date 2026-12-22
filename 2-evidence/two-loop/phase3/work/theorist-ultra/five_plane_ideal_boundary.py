"""Forced Pfaffian order of the first horizontal symbol on a generic decomposable-spinor incidence fibre."""
from five_plane_first_jet import *
@cache
def boundary(beta,k):
    r=len(beta)-2;t=r;rows=[]
    for i in range(t+1):
        for j in range(i+1):
            for a in range(j//2+1):
                sh=(k-7-i+j-a,k-7-i+ a)
                w=sh+beta;rho=tuple(range(len(w),0,-1));z=tuple(a+b for a,b in zip(w,rho));u=sorted(map(abs,z),reverse=True)
                x=None
                if u[-1] and len(set(u))==len(u):
                    q=sum(v<0 for v in z)+sum((v<y)+(v+y<0) for l,v in enumerate(z) for y in z[l+1:]);x=(q,tuple(v-y for v,y in zip(u,rho)))
                if x and x[0]==i:rows.append([i,j,a,x[0],x[1]])
    return rows

