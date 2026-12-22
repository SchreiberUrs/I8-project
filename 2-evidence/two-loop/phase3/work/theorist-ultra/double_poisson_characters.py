"""Count torus-character monomials on a regular rank-one mixed Hessian jet slice."""
from itertools import product
from collections import defaultdict,Counter
def count():
    weights=Counter()
    for a,b,c,d in product(range(9),repeat=4):
        n=a+b+c+d-2
        if 1<=n<=6 and a+c and b+d and c*d==0:weights[n,c,d,a-b]+=1
    from math import comb
    table={(0,0,0,0):1}
    for (n,c,d,h),m in sorted(weights.items()):
        now=defaultdict(int)
        for (v,x,y,t),coef in table.items():
            for k in range((12-v)//n+1):
                xx=x+k*c;yy=y+k*d
                if max(xx,yy)>7:break
                now[v+k*n,xx,yy,t+k*h]+=coef*comb(m+k-1,k)
        table=now
    print('independent positive-degree jet variables',sum(weights.values()),'monomials at degree 12, transverse weights 7,7 and longitudinal difference 0:',table.get((12,7,7,0),0))
if __name__=='__main__':count()

