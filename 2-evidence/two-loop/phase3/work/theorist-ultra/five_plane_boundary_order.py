"""Forced Pfaffian order of the first horizontal symbol on a generic decomposable-spinor incidence fibre."""
from five_plane_first_jet import *
@cache
def boundary(beta,k):
    r=len(beta)-2;t=r-1;rows=[]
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
def run(save):
    src=ROOT/'five-plane-first-jet.json';res=[];digest=[]
    for old in load(src)['arities']:
        n=old['n'];v=[]
        for beta in partitions(n-4,4):
            if sum(beta)%2:continue
            k=4+max(beta)
            while k<=12 and not boundary(beta,k):k+=1
            v.append((beta,k,boundary(beta,k)))
        res.append(dict(n=n,orders=v));digest.append([n,sorted(Counter(k-4-max(b) for b,k,w in v).items())])
    print(digest,flush=True)
    z=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),src,ROOT/'five_plane_first_jet.py')},rows=res,extra=digest)
    if save:(ROOT/'five-plane-boundary-order.json').write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
