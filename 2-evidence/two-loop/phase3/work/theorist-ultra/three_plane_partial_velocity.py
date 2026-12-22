"""Flag refinements of the three-plane horizontal-jet bound using one or two necessary momentum orthogonalities."""
from three_plane_horizontal import *
@cache
def partial(n,beta,nu,k):
    d=12-sum(nu);h=max(nu,default=0);r=n-1-k
    theta=tuple(h-x for x in reversed(nu+(0,)*(r-len(nu))) if x<h);e=Counter()
    for a in product(*(range(min(x,k)+1) for x in theta)):
        if any(x<y for x,y in zip(a,a[1:])):continue
        a=tuple(x for x in a if x);i=sum(a)
        if k==1:weights=[(2*h+2*i,0)]
        else:
            # Schur_(alpha') (A tensor L) = A^i tensor Schur_(alpha') L.
            p=len(a);q=sum(v>=2 for v in a);weights=[(3*h+i+j,h+i-j) for j in range(q,p+1)]
        for x,y in weights:
            t=bott(n,d,beta,y,x)
            if t and t[0]<=i:e[t[0]-i]+=cross(n,t[1],theta,a,h%2)
    rank=0
    for t in range(min(e.keys(),default=0),0):rank=e[t]-rank;assert rank>=0,(n,beta,nu,k,e)
    assert e[0]>=rank,(n,beta,nu,k,e)
    return e[0]-rank
def run(save):
    src=ROOT/'three-plane-jet-fibres.json';raw=json.loads(src.read_bytes());out=[]
    for ar in raw['rows']:
        n=ar['n'];rows=[];J=ar['positive_order_limit'];before=Counter();after=Counter();nb=0
        for nu,b,L,m,v in ar['rows']:
            j=sum(nu);nu=tuple(nu);b=tuple(b);c1=partial(n,b,nu,1);c2=partial(n,b,nu,2);cut=min(L,c1,c2)
            if not j:assert cut==L,(n,b,L,c1,c2)
            before[j]+=L;after[j]+=cut;nb+=cut<L
            rows.append([nu,b,L,c1,c2,cut,m,v])
        print(n,nb,dict(before),dict(after),flush=True)
        out.append(dict(n=n,rows=rows,previous_labels=before,revised_labels=after))
    z=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),src,ROOT/'three_plane_horizontal.py')},rows=out)
    if save:(ROOT/'three-plane-partial-velocity.json').write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
