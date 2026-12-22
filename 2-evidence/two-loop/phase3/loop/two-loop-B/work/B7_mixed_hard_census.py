"""True hard Euler cohomology sheaves with all possible remaining intrinsic soft legs."""
from B7_four_adjacent import *
from B5_four_soft_page import char
from B7_flavour_sieve import kostka
from itertools import combinations
def conv(a,b):
    c=Counter()
    for u,x in a.items():
        for v,y in b.items():c[tuple(i+j for i,j in zip(u,v))]+=x*y
    return c
U=(0,0,0);rho3=(4,2,0)
@cache
def sym(n):return Counter((2*i,2*j,2*(n-i-j)) for i in range(n+1) for j in range(n-i+1))
@cache
def ext(h):return Counter(tuple(2*int(j in I) for j in range(3)) for I in combinations(range(3),h))
@cache
def one(n,h):return conv(sym(n-h),ext(h))
@cache
def tensor_euler(a,p):
    if not a:return {U:1} if p==0 else {}
    n=a[-1];out=Counter()
    for i in range(min(3,n,p)+1):out.update(conv(tensor_euler(a[:-1],p-i),one(n,i)))
    return out
@cache
def euler(a,p):
    v=Counter()
    for j in range(p+1):
        for w,n in tensor_euler(a,j).items():v[w]+=(-1)**(p-j)*n
    assert min(v.values(),default=0)>=0
    return {k:x for k,x in v.items() if x}
@cache
def second(ww):
    if not ww:return {U:1}
    return conv(second(ww[:-1]),char(ww[-1]))
@cache
def coupled(a,p,ww,req):
    H=euler(a,p);S=second(ww);x=0
    if len(H)<len(S):S,H=H,S
    for perm,sg in PER:
        tgt=tuple(req[j]+rho3[j]-rho3[perm[j]] for j in range(3))
        for w,c in S.items():x+=c*sg*H.get(tuple(l-r for l,r in zip(tgt,w)),0)
    assert x>=0
    return x
@cache
def table(soft,hard,h):
    m=len(hard);N=sum(hard);assert N>0;z=Counter();tags=[]
    for word in product(*(info(k,max(0,k-3)) for k in soft)):
        if word:names,ts,ww,ns=zip(*word)
        else:names=ts=ww=ns=()
        uu=sum(3*t-4*max(0,k-3)-2*(3+max(0,k-3)-k) for k,t in zip(soft,ts))
        delta=6+3*h-names.count('X')-2*names.count('Y')
        for i,dd,mu in bott_table():
            if dd!=delta:continue
            g=h-i;pp=4+3*m+2*N-3*g-40+uu
            if pp%3:continue
            p=pp//3
            if not 0<=p<N or p>3*m:continue
            tw=g-m-p;req=tuple(x-y-tw for x,y in zip(mu,(5,3,1)))
            if sum(req)!=2*N+sum(map(sum,ww)):continue
            n=coupled(hard,p,tuple(sorted(ww)),req)*prod(ns)
            if n:z[i,p]+=n;tags.append([i,p,''.join(names),list(ts),n])
    return z,tags
def run():
    src=R/'B7-flavour-sieve.json';base=json.loads(src.read_bytes());rows=[];new=[]
    for v in base['rows']:
        k=v['k'];w=v['w'];J=v['remaining'];hard=tuple(sorted(q for j,q in enumerate(k) if j not in J));soft=tuple(k[i] for i in J)
        if not sum(hard):continue
        t=[table(soft,hard,h) for h in (0,1,2)];dims=[sum(z.values()) for z,a in t]
        lb=max(0,dims[1]-dims[0]-dims[2])
        if lb:new.append([soft,hard,dims,lb])
        rows.append(dict(k=k,w=w,soft=soft,hard=hard,dimensions=dims,lower=lb,slots=[vs for z,vs in t]))
    p=R/'B7-mixed-hard-census.json';p.write_text(json.dumps(dict(rows=rows,inputs={q.name:sha256(q.read_bytes()).hexdigest() for q in (Path(__file__),src,R/'B5_four_soft_page.py',R/'B5_mixed_soft_plane.py')}),separators=(',',':'))+'\n')
    print('hard-improved',len(rows),'positive first pages',sum(r['dimensions'][1]>0 for r in rows),'isolated',len(new),new[:30],sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':run()
