"""Branch the symplectic Ward oscillator on a five-dimensional tangent plane into the physical angular harmonics."""
from five_plane_labels import *
from itertools import permutations,product
from collections import defaultdict
from math import prod
POS=[tuple(int(k==i)+int(k==j) for k in range(4)) for i in range(4) for j in range(i,4)]
@cache
def kost(k,d):
    if min(d)<0 or sum(d)%2:return 0
    if not k:return int(not any(d))
    v=POS[k-1];return sum(kost(k-1,tuple(x-i*t for x,t in zip(d,v))) for i in range(min(x//t for x,t in zip(d,v) if t)+1))
@cache
def gl(gamma):
    rho=(4,3,2,1);u=tuple(i+j for i,j in zip(gamma,rho));out=Counter();s=gamma[0]
    test=list(tuple(reversed(v)) for v in combinations_with_replacement(range(-s,s+1),4) if (sum(v)-sum(gamma))%2==0)
    signs=[]
    for w in permutations(range(4)):
        a=(-1)**sum(w[i]>w[j] for i in range(4) for j in range(i+1,4))
        for sg in product((-1,1),repeat=4):
            z=tuple(u[i]*t-v for i,t,v in zip(w,sg,rho))
            if min(z)>=-s:signs.append((z,a*prod(sg)))
    for v in test:
        m=sum(s*kost(10,tuple(r-i for r,i in zip(z,v))) for z,s in signs if all(r>=i for r,i in zip(z,v)))
        assert m>=0
        if m:out[tuple(x-v[-1] for x in v)]+=m
    return out
def dimA(h):
    a=b=1
    for i in range(len(h)):
        for j in range(i+1,len(h)):a*=h[i]-h[j]+j-i;b*=j-i
    assert not a%b;return a//b
def dimC(h):
    n=len(h);r=list(range(n,0,-1));x=[a+b for a,b in zip(h,r)];a=prod(x);b=prod(r)
    for i in range(n):
        for j in range(i+1,n):a*=x[i]**2-x[j]**2;b*=r[i]**2-r[j]**2
    assert not a%b;return a//b
@cache
def schur2(h):
    # Four eigenvalues xy, x/y, y/x, 1/(xy). Restrict GL ranks one at a time.
    weights=((1,1),(1,-1),(-1,1),(-1,-1))
    n=len(h)
    if not n:return {(0,0):1}
    out=Counter()
    for v in product(*[range(h[i+1],h[i]+1) for i in range(n-1)]):
        e=sum(h)-sum(v);a,b=weights[n-1]
        for (x,y),m in schur2(v).items():out[x+e*a,y+e*b]+=m
    return out
@cache
def internal(gamma):
    R=gl(gamma);assert sum(dimA(h)*m for h,m in R.items())==dimC(gamma)
    ang=Counter();sph=Counter();conn=Counter()
    for h,m in R.items():
        if h[1]+h[2]==h[0]:
            u,v=h[1:3];conn[u,v]+=m
            if not u%2 and not v%2:sph[u,v]+=m
        a=schur2(h)
        for l in range(0,12,2):
            ang[l]+=m*(a.get((0,2*l),0)-a.get((2,2*l),0)-a.get((0,2*l+2),0)+a.get((2,2*l+2),0))
    assert min(ang.values())>=0;return R,sph,ang
def run(save):
    src=ROOT/'five-plane-reduced-labels.json';raw=load(src)['rows'];out=[]
    for item in raw:
        n=item['n'];s=n-4;abs0=nat0=0;rr=[];dims=0
        for beta,lo,hi,e in item['rows']:
            assert lo==hi
            gamma=tuple(s-sum(x>=i for x in beta) for i in (4,3,2,1));R,X,Y=internal(gamma)
            abs0+=hi*sum(X.values());nat0+=hi*sum(Y[k] for k in (2,4,6,8,10));rr.append(dict(beta=beta,dual=gamma,label=hi,absolute=[[u,v,m] for (u,v),m in sorted(X.items())],native=[Y[l] for l in (2,4,6,8,10)]))
        # The entire symplectic dual pair, including odd and non-crossed types, reconstructs the original exterior dimension.
        for beta in partitions(s,4):
            gam=tuple(s-sum(x>=i for x in beta) for i in (4,3,2,1));dims+=dimC(beta)*dimC(gam)
        assert dims==2**(8*s)
        print(n,abs0,nat0,flush=True);out.append(dict(n=n,absolute=abs0,native=nat0,rows=rr))
    z=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),src,ROOT/'five_plane_labels.py')},rows=out)
    if save:(ROOT/'five-plane-polarizations.json').write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
