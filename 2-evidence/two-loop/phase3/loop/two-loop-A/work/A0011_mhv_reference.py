"""Off-divisor reference-spinor reconstruction of the six-wave MHV quintic return.
Stripped E5 has one Mandelstam invariant and four dotted indices at each leg."""
from A0011_quintic_covariant import physical_coeff,Q,T,W
from itertools import combinations
from math import prod
def br(x,y):return x[0]*y[1]-x[1]*y[0]
def body(rs,m):
    ans=0
    for i,j in combinations(range(5),2):
        a,b,c=[h for h in range(5) if h not in (i,j)]
        ans+=m[i][j]*br(rs[i],rs[j])**4*(br(rs[a],rs[b])*br(rs[b],rs[c])*br(rs[c],rs[a]))**2
    return ans
def terms(l,t,ref):
    n=6;u=[br(a,ref) for a in l]
    mass=[[br(a,b)*br(t[i],t[j]) for j,b in enumerate(l)] for i,a in enumerate(l)]
    out={}
    for i,j in combinations(range(6),2):
        labels=[(i,j)]+[(h,) for h in range(6) if h not in (i,j)]
        d=[[sum(mass[a][b] for a in A for b in B) for B in labels] for A in labels]
        rs=[tuple(u[i]*t[i][h]+u[j]*t[j][h] for h in range(2))]+[t[h[0]] for h in labels[1:]]
        out[i,j]=br(t[i],t[j])*body(rs,d)/(br(l[i],l[j])*(u[i]*u[j])**2)
    return out
def main():
    frame=137;l,t=T.m.frame(6,frame)
    ans=[sum(terms(l,t,tuple(map(Q,(1,k)))).values()) for k in (3,7,11)]
    return list(map(str,ans))
if __name__=='__main__':print(main())

