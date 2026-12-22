"""Necessary horizontal conditions over every pencil or line of three-plane momentum quadratics."""
from three_plane_partial_velocity import *
@cache
def plethysm(g):
    a,b,c=g+(0,)*(3-len(g));m=sum(g);weights=Counter()
    for u in range(b,a+1):
        for v in range(c,b+1):
            for z in range(v,u+1):weights[2*(z-(m-u-v))]+=1
    ans=[]
    for ell in range(0,2*m+1,2):
        q=weights[ell]-weights[ell+2];assert q>=0
        if q:ans.append((m+ell//2,m-ell//2,q))
    assert sum((u-v+1)*q for u,v,q in ans)==(a-b+1)*(a-c+2)*(b-c+1)//2
    return ans
@cache
def relative(k,h,a):
    g=(0,)*(3-k)+tuple(h+sum(v>=i for v in a) for i in range(1,k+1))
    x=tuple(v+2-i for i,v in enumerate(g))
    if len(set(x))<3:return None
    deg=sum(y<z for i,z in enumerate(x) for y in x[:i])
    shape=tuple(t-2+i for i,t in enumerate(sorted(x,reverse=True)));return deg,shape
@cache
def pencil(n,beta,nu,k):
    d=12-sum(nu);h=max(nu,default=0);r=n-1-k
    th=tuple(h-x for x in reversed(nu+(0,)*(r-len(nu))) if x<h);e=Counter()
    for a in product(*(range(min(x,k)+1) for x in th)):
        if any(x<y for x,y in zip(a,a[1:])):continue
        a=tuple(x for x in a if x);i=sum(a);R=relative(k,h,a)
        if R is None or R[0]>i:continue
        for p,q,m in plethysm(R[1]):
            t=bott(n,d,beta,p,q)
            if t and t[0]+R[0]<=i:e[t[0]+R[0]-i]+=m*cross(n,t[1],th,a,h%2)
    rank=0
    for k0 in range(min(e.keys(),default=0),0):rank=e[k0]-rank;assert rank>=0,(n,beta,nu,k,e)
    assert e[0]>=rank,(n,beta,nu,k,e)
    return e[0]-rank
def run(save):
    src=ROOT/'three-plane-partial-velocity.json';raw=json.loads(src.read_bytes());out=[]
    for ar in raw['rows']:
        n=ar['n'];rows=[];old=Counter();new=Counter()
        for nu,b,L,x,y,prev,m,ang in ar['rows']:
            nu=tuple(nu);b=tuple(b)
            if not prev:continue
            u=pencil(n,b,nu,1);v=pencil(n,b,nu,2);cut=min(prev,u,v);rows.append([nu,b,prev,u,v,cut,m,ang])
            old[sum(nu)]+=prev;new[sum(nu)]+=cut
            if not nu:assert cut==L
        print(n,dict(old),dict(new),flush=True);out.append(dict(n=n,rows=rows,original=old,revised=new))
    z=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),src,ROOT/'three_plane_horizontal.py')},rows=out)
    if save:(ROOT/'three-plane-pencil-velocity.json').write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
