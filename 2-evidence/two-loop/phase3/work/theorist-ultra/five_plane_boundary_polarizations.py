"""Internal normal-linear five-plane symbols for the ordinary absolute and native angular families."""
from five_plane_polarizations import *
@cache
def two_by_two(h):
    # Branch SU(4) to S(U(2)xU(2)). Use a joint weight character on the two SU(2)s and their relative charge.
    weights=((1,0,1),(-1,0,1),(0,1,-1),(0,-1,-1));n=len(h)
    if not n:return {(0,0,0):1}
    z=Counter()
    for v in product(*[range(h[i+1],h[i]+1) for i in range(n-1)]):
        d=sum(h)-sum(v);a,b,c=weights[n-1]
        for (x,y,t),m in two_by_two(v).items():z[x+a*d,y+b*d,t+c*d]+=m
    return z
def factor(gamma):
    R=gl(gamma);native=[0]*5;absolute=0;types=Counter()
    for h,m in R.items():
        A=schur2(h);W=two_by_two(h)
        absolute+=m*(W.get((1,1,0),0)-W.get((3,1,0),0)-W.get((1,3,0),0)+W.get((3,3,0),0))
        for i,l in enumerate((2,4,6,8,10)):
            native[i]+=m*(A.get((2,2*l),0)-A.get((4,2*l),0)-A.get((2,2*l+2),0)+A.get((4,2*l+2),0))
        p0,q0,r0=h[:3];a=(p0+q0-r0)//2;b=(p0-q0+r0)//2;c=(p0-q0-r0)//2
        assert not (p0+q0-r0)%2 and a>=b>=abs(c)
        for u in range(b,a+1):
            for v in range(abs(c),b+1):
                if not u%2 and not v%2:types[u,v]+=m
    assert absolute>=0 and min(native)>=0
    return absolute,native,types
def run(save):
    src=ROOT/'five-plane-boundary-jet.json';out=[]
    for rec in load(src)['arities']:
        n=rec['n'];s=n-4;rows=[];abs0=0;nat0=[0]*5
        for v in rec['cells']:
            b=v['beta'];gam=tuple(s-sum(t>=i for t in b) for i in (4,3,2,1));a,y,up=factor(gam);L=v['upper'];abs0+=a*L
            nat0=[e+L*f for e,f in zip(nat0,y)]
            rows.append(dict(beta=b,label=L,absolute=a,native=y,spherical=[[u,v,m] for (u,v),m in sorted(up.items())]))
        print(n,abs0,nat0,sum(nat0),flush=True);out.append(dict(n=n,absolute=abs0,native=nat0,rows=rows))
    z=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),src,ROOT/'five_plane_polarizations.py')},rows=out)
    if save:(ROOT/'five-plane-boundary-polarizations.json').write_text(json.dumps(z,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
