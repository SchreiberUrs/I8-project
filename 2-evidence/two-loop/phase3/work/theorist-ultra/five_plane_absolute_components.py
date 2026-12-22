"""Outer SU(4) trace and the paired physical reflection characters on a five-plane."""
from five_plane_quaternion_components import *
@cache
def signedpoly(h):
    if not h:return {(0,0):1}
    n=len(h);out=Counter();a,b=((1,0),(1,0),(0,1),(0,1))[n-1]
    for v in product(*[range(h[i+1],h[i]+1) for i in range(n-1)]):
        e=sum(h)-sum(v);sg=(-1)**(e*int(n%2==0))
        for (x,y),t in signedpoly(v).items():out[x+e*a,y+e*b]+=sg*t
    return {k:v for k,v in out.items() if v}
@cache
def tilted(gamma):
    T=Counter()
    for h,total,m in gl_full(gamma):
        d=(total-sum(h))//4
        for (i,j),v in signedpoly(h).items():T[i+2*d,j+2*d]+=v*m
    T=Counter({k:v for k,v in T.items() if v})
    assert all(T[-i,j]==T[i,j] and T[j,i]==T[i,j] for i,j in T)
    return T
@cache
def fold(gamma):
    T=tilted(gamma);R=gl(gamma);S=T.copy()
    for i,j in ((2,-2),(0,2),(2,0),(2,2)):
        nxt=S.copy()
        for (x,y),d in S.items():nxt[x-i,y-j]-=d
        S=nxt
    ans={}
    for h,m in R.items():
        if h[0]!=h[1]+h[2]:continue
        u,v=h[1],h[2];tr=S[u+v,u-v]
        assert m>=abs(tr) and not (m-tr)%2,(gamma,h,m,tr)
        ans[u,v]=tr
    assert all((a+b)%2 or (a+b)//2<0 or (a-b)//2<0 or (a+b)//2<(a-b)//2 or not z or (a+b>>1,a-b>>1) in ans for (a,b),z in S.items() if a>=b>=0)
    return ans
@cache
def first(gamma):
    m=factor(gamma)[0];T=tilted(gamma)
    # Use the natural W4-vector lift of the exchange of its two SU(2) half-spinors.
    pair=sum(t for (a,b),t in T.items() if a-b==2)-sum(t for (a,b),t in T.items() if a-b==6)
    p=T[1,1]-T[3,1]-T[1,3]+T[3,3];w=T[1,1]-T[3,3]
    assert all(abs(t)<=m and not (m-t)%2 for t in (p,w,pair)),(gamma,m,p,w,pair)
    vals=[m+a*p+b*w+a*b*pair for a,b in product((-1,1),repeat=2)]
    if min(vals)<0 or any(z%4 for z in vals):vals=[m+a*p+b*w-a*b*pair for a,b in product((-1,1),repeat=2)]
    assert min(vals)>=0 and not any(z%4 for z in vals)
    # Allow either common lift when assigning the sign to the physical coefficient.
    return [m,p,w,pair,(m+abs(w)+abs(p)+abs(pair))//4]
def run(save):
    B=ROOT/'five-plane-polarizations.json';J=ROOT/'five-plane-boundary-polarizations.json';K=ROOT/'five-plane-rank-four-ideal.json';body=load(B)['rows'];jet0={v['n']:v['rows'] for v in load(J)['rows']};ideals={(v['n'],tuple(w['beta'])):w['upper'] for v in load(K)['arities'] for w in v['cells']};out=[]
    for rec in body:
        n=rec['n'];s=n-4;rs=[];sall=sker=sjet=0;jets={tuple(z['beta']):z for z in jet0.get(n,[])}
        for v in rec['rows']:
            b=tuple(v['beta']);g=tuple(v['dual']);R=fold(g);tb=[]
            for u,w,m in v['absolute']:
                tr=R[u,w];tb.append([u,w,m,tr,(m+abs(tr))//2])
            k=min(v['label'],ideals.get((n,b),0));total=sum(t[-1] for t in tb);sall+=v['label']*total;sker+=k*total
            r=first(g);sjet+=jets.get(b,{}).get('label',0)*r[-1];rs.append(dict(beta=b,absolute=tb,first=r))
        # A first-jet label need not occur in the body. Compute its component test separately too.
        done={tuple(v['beta']) for v in rec['rows']}
        for b,z in jets.items():
            if b not in done:
                g=tuple(s-sum(t>=i for t in b) for i in (4,3,2,1));r=first(g);sjet+=z['label']*r[-1];rs.append(dict(beta=b,absolute=[],first=r))
        print(n,sall,sker,sjet,flush=True);out.append(dict(n=n,rows=rs,body=sall,ideal=sker,derivative=sjet))
    z=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),B,J,K,ROOT/'five_plane_quaternion_components.py')},arities=out)
    if save:(ROOT/'five-plane-absolute-components.json').write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
