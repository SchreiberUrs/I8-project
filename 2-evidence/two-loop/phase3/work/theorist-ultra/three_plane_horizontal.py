"""Crossed Borel-Weil-Bott groups of the horizontal Taylor bundles over odd orthogonal two-plane Grassmannians."""
from ordinary_site_bounds import *
from A0022_orthogonal import signed_conjugacy,hs_signed
from A0020_fourdim import parts,zc
from A0020_gale_price_rank import skew
from A0020_gale_terms import character
from math import factorial
from itertools import product
from functools import cache
from collections import Counter
from time import monotonic
@cache
def reduced(n,beta):
    if len(beta)<=n//2:return beta
    col=n-len(beta);assert sum(x>1 for x in beta)<=col
    return tuple((beta[i] if i<len(beta) else 0) for i in range(col))
@cache
def oshape(n,hw,central=0):
    g=tuple(k for k in hw if k)
    if sum(g)%2==central:return g
    assert n%2 and len(g)<=n//2
    return g+(1,)*(n-2*len(g))
@cache
def sym2steps(alpha):
    b=sum(alpha)
    tr=tuple(sum(x>=i for x in alpha) for i in range(1,1+max(alpha,default=0)))
    vals=Counter()
    for c in parts(b):
        h=Counter({0:1})
        for q in c:
            z=Counter()
            for i,v in h.items():
                for p in (-2*q,0,2*q):z[i+p]+=v
            h=z
        ch=character(tr,c)*factorial(b)//zc(c)
        for i,v in h.items():vals[i]+=ch*v
    out=[]
    for ell in range(2*b+1):
        r=vals[ell]-vals[ell+2];assert r>=0 and r%factorial(b)==0
        if r:out.append((b+ell//2,b-ell//2,r//factorial(b)))
    return out
@cache
def stages(theta):
    out=[]
    for a in product(*(range(min(v,3)+1) for v in theta)):
        if any(x<y for x,y in zip(a,a[1:])):continue
        a=tuple(v for v in a if v)
        for p,q,m in sym2steps(a):out.append((sum(a),a,p,q,m))
    return out
@cache
def bott(n,d,beta,p,q):
    r=n//2;v=reduced(n-4,beta);w=(d-q,d-p)+v+(0,)*(r-2-len(v))
    rho=tuple(n-2*i-2 for i in range(r));x=tuple(2*a+b for a,b in zip(w,rho))
    if not all(x) or len(set(abs(t) for t in x))!=r:return None
    deg=sum(t<0 for t in x)+sum((x[i]-x[j]<0)+(x[i]+x[j]<0) for i in range(r) for j in range(i+1,r))
    y=sorted(map(abs,x),reverse=True);hw=tuple((t-a)//2 for t,a in zip(y,rho))
    return deg,oshape(n,hw,sum(beta)%2)
@cache
def signavg(n,shape):
    vals=Counter();d=shape[0]+len(shape)+1 if shape else 0
    for a,b,w in signed_conjugacy(n):
        c=tuple(sorted(a+b));vals[c]+=w*schur(shape,hs_signed(a,b,d),True,0)
    for c,t in vals.items():
        den=2**n*factorial(n)//zc(c);assert t%den==0;vals[c]=t//den
    return vals
@cache
def cross(n,shape,theta,alpha,sg):
    z=sum(factorial(n)//zc(c)*v*skew(theta,alpha,c)*(-1)**(sg*(n-len(c))) for c,v in signavg(n,shape).items())
    assert z>=0 and z%factorial(n)==0;return z//factorial(n)
@cache
def label(n,beta,nu):
    s=n-4;j=sum(nu);h=max(nu,default=0);d=12-j
    if d<(reduced(s,beta)+(0,))[0]:return 0,0,0
    bare=oshape(n,(d,d)+reduced(s,beta),sum(beta)%2)
    rough=cross(n,bare,nu,(),0)
    if not rough:return 0,0,0
    theta=tuple(h-x for x in reversed(nu+(0,)*(s-len(nu))) if x<h)
    e=Counter()
    for i,a,p,q,m in stages(theta):
        z=bott(n,d-3*h,beta,p,q)
        if z is None or z[0]>i:continue
        k,g=z;e[k-i]+=m*cross(n,g,theta,a,h%2)
    inc=0
    for k in range(min(e.keys(),default=0),0):inc=e[k]-inc;assert inc>=0,(n,beta,nu,k,e)
    assert e[0]>=inc,(n,beta,nu,e,inc)
    return min(rough,e[0]-inc),rough,e[0]-inc
def run(save):
    src=ROOT/'ordinary-site-bounds.json';full=json.loads(src.read_bytes())['rows'];out=[];st=monotonic()
    for n in (5,7,9):
        s=n-4;bb=[v for v in partitions_box(s,8) if len(v)+sum(x>=2 for x in v)<=s and not sum(v)%2]
        rows=[];count=0;gross=Counter();net=Counter()
        for j in range(13):
            for ns in parts(j):
                nu=ns[::-1]
                if len(nu)>s:continue
                for beta in bb:
                    L,bare,bottcap=label(n,beta,nu);count+=1
                    if L:rows.append((nu,beta,L,bare,bottcap));net[j]+=L
                    gross[j]+=bare
        old={tuple(b):l for b,dd,l,mm in next(x['shapes'] for x in full if x['n']==n)}
        assert {tuple(b):L for nu,b,L,*_ in rows if not nu}==old
        out.append(dict(n=n,tested=count,nonzero=rows,raw_by_order=gross,horizontal_by_order=net))
        print(n,count,len(rows),dict(net),'seconds',round(monotonic()-st,1),flush=True)
    z=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),src,ref/'A0020_gale_price_rank.py',ref/'A0020_gale_terms.py',ref/'A0022_orthogonal.py')},rows=out)
    if save:(ROOT/'three-plane-horizontal.json').write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
