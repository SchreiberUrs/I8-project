"""Taylor derivatives through order seven of G(x)=J(x0,x1,F(x)) at F(0)=0."""
from clebsch_jet_probe import np,inds,cuts
from math import factorial
def jet(F,rng):
    n=len(F[(0,)]);I=[v for d in range(8) for v in inds(d)];power=[{v:int(not v) for v in I},{v:(F[v] if v else 0) for v in I}]
    # Ordinary powers, truncated, multiplied by integer Taylor monomials x0^a*x1^b.
    for j in range(2,8):
        prev=power[-1];power.append({v:sum(m*prev[x]*F[y] for x,y,m in cuts(v) if y and len(x)>=j-1) if len(v)>=j else 0 for v in I})
    W={(a,b,c):rng.integers(-1,2,n,np.int64) for a in range(8) for b in range(8-a) for c in range(8-a-b) if (a or b) and a+b+c<=7}
    out={}
    for v in I[1:]:
        i,j=v.count(0),v.count(1);z=0
        for a in range(i+1):
            for b in range(j+1):
                if not a+b:continue
                rem=tuple([0]*(i-a)+[1]*(j-b)+[k for k in v if k>1]);s=factorial(i)//factorial(i-a)*(factorial(j)//factorial(j-b))
                for c in range(len(rem)+1):z=z+s*W[a,b,c]*power[c][rem]
        out[v]=z if not isinstance(z,int) else np.full(n,z,np.int64)
    return out

