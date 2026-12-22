"""The ordinary four-plane chiral oscillator inside the five-plane symplectic dual pair."""
from five_plane_polarizations import *
@cache
def genK(s):
    pos=[tuple(int(k==i)+int(k==j) for k in range(s)) for i in range(s) for j in range(i,s)]
    @cache
    def C(k,d):
        if min(d,default=0)<0 or sum(d)%2:return 0
        if not k:return int(not any(d))
        v=pos[k-1];return sum(C(k-1,tuple(x-i*t for x,t in zip(d,v))) for i in range(min(x//t for x,t in zip(d,v) if t)+1))
    return lambda d:C(len(pos),d)
@cache
def altern(beta,bot):
    n=len(beta);rho=tuple(range(n,0,-1));x=[a+r for a,r in zip(beta,rho)];out=[]
    for perm in permutations(range(n)):
        a=(-1)**sum(perm[i]>perm[j] for i in range(n) for j in range(i+1,n))
        for eps in product((-1,1),repeat=n):
            q=tuple(x[t]*u-r for t,u,r in zip(perm,eps,rho))
            if min(q,default=0)>=bot:out.append((q,a*prod(eps)))
    return out
@cache
def branching(beta,mu):
    if not beta:return int(not mu)
    lam=tuple(x-4 for x in mu);K=genK(len(beta));return sum(a*K(tuple(x-y for x,y in zip(q,lam))) for q,a in altern(beta,min(lam)) if all(x>=y for x,y in zip(q,lam)))
def run(save):
    src=ROOT/'five-plane-polarizations.json';raw=load(src)['rows'];hard=load(TRACK/'A0020-gale-rank.json')['rows'];res=[]
    for item in raw:
        n=item['n'];s=n-4;rows=[];bb=partitions(s,4)
        mus=sorted(set(tuple(v[3]) for v in hard if v[0]==n and v[1]<=2 and v[6]))
        for mu in mus:
            tr=tuple(sum(t>=i for t in mu) for i in range(1,9));target=dimA(tr);B=[]
            for beta in bb:
                if (sum(beta)-sum(mu))%2:continue
                d=branching(beta,mu)
                if d:
                    assert d>0;gam=tuple(s-sum(x>=i for x in beta) for i in (4,3,2,1));B.append([beta,d,dimC(gam)])
            assert sum(d*t for b,d,t in B)==target,(n,mu,target,B);rows.append([mu,[[b,d] for b,d,t in B]])
        print(n,len(mus),sum(len(r[1]) for r in rows),flush=True);res.append(dict(n=n,rows=rows))
    data=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),src,TRACK/'A0020-gale-rank.json')},arities=res)
    if save:(ROOT/'five-plane-four-branches.json').write_text(json.dumps(data,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
