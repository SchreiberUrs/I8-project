"""Independent order-41 torus and literal cycle-type replay of the seven-wave counts."""
from B7_global_dimensions import R,specs,sha256,json,Path,combinations,np,prod
from math import factorial
from collections import Counter
from functools import cache
def run():
    L=41;p=100138883
    while (p-1)%41:p+=1
    from B7_global_dimensions import isprime
    while not isprime(p):p+=41
    g=next(v for a in range(2,p) if (v:=pow(a,(p-1)//L,p))!=1)
    nodes=np.array(list(combinations(range(1,21),5)),np.int64);roots=np.array([pow(g,i,p) for i in range(L)],np.int64)
    def det(exp,k):
        # Exterior expansion by successive rows. Every minor stays reduced.
        v={0:1}
        for e in exp:
            u={}
            for j in range(5):
                s=(roots[e*k*nodes[:,j]%L]-roots[-e*k*nodes[:,j]%L])%p;b=1<<j
                for mask,a in v.items():
                    if mask&b:continue
                    t=mask|b;c=(-1)**(mask>>(j+1)).bit_count()
                    u[t]=(u.get(t,0)+c*a*s)%p
            v=u
        return v[31]
    rho=(9,7,5,3,1)
    @cache
    def denom(k):
        d=det(rho,k);return np.array([pow(int(y),-1,p) for y in d],np.int64)
    @cache
    def char(t,s,k):
        return det(tuple(x+y for x,y in zip(rho,(t,*s))),k)*denom(k)%p
    D=det(rho,1);wt=((-D*D)%p)*pow(pow(L,5,p),-1,p)%p
    assert int(wt.sum()%p)==1
    def parts(n,maxpart):
        if not n:yield []
        for j in range(min(n,maxpart),0,-1):
            for a in parts(n-j,j):yield [j]+a
    e=28
    @cache
    def adams(k,t):
        return ((-1)**((k-1)*t)*sum(char(t+2,s,k) for s in specs(t+2)))%p
    A=[np.zeros(len(nodes),np.int64) for _ in range(e+1)];npart=0
    for part in parts(7,7):
        c=Counter(part);den=prod(k**h*factorial(h) for k,h in c.items());v=[1]+[0]*e
        for k in part:
            v=[sum(v[i-k*j]*adams(k,j)%p for j in range(i//k+1))%p for i in range(e+1)]
        for i in range(e+1):A[i]=(A[i]+v[i]*pow(den,-1,p))%p
        npart+=1
    assert npart==15
    # Chi(Lambda^j V) by Weyl for j<=5 and Hodge dual for j>=6.
    ext=[1]+[char(2,tuple([2]*(i-1)+[0]*(5-i)),1) for i in range(1,6)]
    ext+=ext[::-1]
    spin=np.ones(len(nodes),np.int64)
    for j in range(5):spin=spin*((roots[nodes[:,j]]+roots[-nodes[:,j]])%p)%p
    ghosts=[1,spin,(ext[1]+ext[2]+ext[5])%p]
    out=[];before=[]
    for i,h in enumerate(ghosts):
        a=sum((-1)**j*A[26+i-2*j]*t%p for j,t in enumerate(ext))%p
        out.append(int((wt*h%p*a%p).sum()%p));before.append(int((wt*h%p*A[26+i]%p).sum()%p))
    src=R/'B7-global-dimensions.json';master=json.loads(src.read_bytes())
    assert out==[k%p for k in master['ward']] and before==[k%p for k in master['before_conservation']]
    doc=dict(period=L,prime=p,nodes=len(nodes),cycle_types=npart,ward=out,independent=before,
        inputs={x.name:sha256(x.read_bytes()).hexdigest() for x in (src,Path(__file__),R/'B7_global_dimensions.py')})
    dest=R/'B7-global-dimension-check.json';dest.write_text(json.dumps(doc,indent=1)+'\n')
    print('second torus',p,out,before,sha256(dest.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':run()
