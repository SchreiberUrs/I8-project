"""Orientation eigenspace caps for positive horizontal jets from the equivariant rectangular-complement resolution."""
from en_kernel_twining import *
from A0020_gale_terms import schur_steps,character
from A0020_gale_price_rank import skew
from A0020_gale_chars import mask
from subprocess import run as native

@cache
def swap_trace(al,L):
    b=sum(al);tr=tuple(sum(x>=j for x in al) for j in range(1,max(al,default=0)+1))
    z=0
    for c in parts(b):
        square=tuple(sorted(x for s in c for x in ([s] if s%2 else [s//2]*2)))
        z+=factorial(b)//zc(c)*character(tr,c)*character(L,square)
    assert z%factorial(b)==0;return z//factorial(b)

@cache
def terms(n,j,m,mu,nu):
    h=nu[0];r=n-5;th=tuple(h-x for x in reversed(nu+(0,)*(r-len(nu))) if x<h)
    lo=4-m+2*h;hi=16-j-m-2*h
    out=[]
    for i,al,L,R,v in schur_steps(th):
        w=(hi-R[1],hi-R[0],*mu,lo+L[0],lo+L[1])
        e=tuple(x+n-1-i for i,x in enumerate(w))
        if len(set(e))<n:continue
        d=sum(a<b for t,b in enumerate(e) for a in e[:t])
        if d>i:continue
        gamma=tuple(a-n+1+i for i,a in enumerate(sorted(e,reverse=True)))
        sw=swap_trace(al,L) if L==R else 0
        if L==R:assert abs(sw)<=v and (sw+v)%2==0 and all(a+b==8 for a,b in zip(gamma,reversed(gamma)))
        out.append((d-i,gamma,(h%2,th,al),v,sw))
    return out

def run(save):
    raw=load(TRACK/'A0020-gale-rank.json')['rows']+load(TRACK/'A0020-angular-gale-rank.json')['rows']
    inputrows={}
    for n,j,m,mu,nu,x,L,alt,c,d,I in raw:
        if not j or not alt or 2*m!=12-j or mu!=[8-x for x in reversed(mu)]:continue
        key=n,j,m,tuple(mu),tuple(nu);inputrows[key]=x,alt
    kk=set();cases=set()
    for (n,j,m,mu,nu) in inputrows:
        for d,g,sp,v,sw in terms(n,j,m,mu,nu):
            kk.add(standardize(g)[0])
            if sw:cases.add((n,foldshape(g),sp))
    atlas={(n,m,tuple(s)):t for n,m,s,t in load(TRACK/'A0020-gale-characters.json')['shapes']}
    missing=kk-set(atlas)
    if missing:
        wanted={(n,m,mask(n,sh)):(n,m,sh) for n,m,sh in missing}
        inp=''.join(f'{n} {m} {k}\n' for n,m,k in wanted)
        proc=native([str(TRACK/'A0020Crossing.exe'),'gale'],cwd=ROOT,input=inp,text=True,capture_output=True,check=True)
        for l in proc.stdout.splitlines():
            n,m,cy,k,v=l.split();atlas.setdefault(wanted[int(n),int(m),int(k)],{})[cy]=int(v)
    @cache
    def spectator(c,sp):
        h,th,al=sp
        return (-1)**(h*(sum(c)-len(c)))*skew(th,al,c)
    @cache
    def dim(g,sp):
        k,s=standardize(g);n=k[0];res=0
        for cy,v in atlas[k].items():
            c=tuple(map(int,cy));res+=factorial(n)//zc(c)*v*(-1)**(s*(n-len(c)))*spectator(c,sp)
        assert res>=0 and res%factorial(n)==0
        return res//factorial(n)
    bound=max(dim(g,sp) for key in inputrows for d,g,sp,v,sw in terms(*key))
    G=23;mod=1;ans=Counter();ps=[]
    for p in primes(G):
        ts=twined(cases,G,p,spectator);ps.append(p)
        for k in cases:ans[k]+=mod*((ts[k]-ans[k])*pow(mod,-1,p)%p)
        mod*=p
        if mod>2*bound:break
    pc=next(primes(29));check=twined(cases,29,pc,spectator)
    for k,v in ans.items():
        if v*2>mod:ans[k]-=mod
        assert ans[k]%pc==check[k] and abs(ans[k])<=bound
    chk={(n,j,m,tuple(mu),tuple(nu)):D for tag,n,j,m,mu,nu,old,diag,r,D,t in load(TRACK/'A0022-horizontal.json')['sectors_with_negative_differentials']}
    out=[]
    for key,(x,alt) in sorted(inputrows.items()):
        n,j,m,mu,nu=key;ee=Counter();T=0;tt=[]
        for d,g,sp,v,sw in terms(*key):
            dt=dim(g,sp);tr=ans[n,foldshape(g),sp] if sw else 0
            if sw:assert abs(tr)<=dt and (dt+tr)%2==0
            ee[d]+=v*dt;T+=abs(sw*tr);tt.append([d,g,sp,v,dt,sw,tr])
        assert min(x,ee[0])==alt
        sub=0
        for d in range(min(ee.keys(),default=0),0):sub=ee[d]-sub;assert sub>=0
        M=ee[0]-sub;L=min(x,M);assert L==chk.get(key,alt)
        U=min(L,(M+min(T,M))//2)
        out.append(dict(arity=n,degree=j,shift=m,shape=mu,normal=nu,available=M,label_dimension_ceiling=L,
                        absolute_trace_sum=T,parity_cap=U,terms=tt))
    for nm in ('A0022_horizontal.py','A0020_gale_terms.py','A0020_gale_price_rank.py','A0020Crossing.cs'):
        pins[nm]=sha256((TRACK/nm).read_bytes()).hexdigest()
    for nm in ('en_kernel_twining.py',Path(__file__).name):pins[nm]=sha256((ROOT/nm).read_bytes()).hexdigest()
    z=dict(input_sha256=pins,sectors=out,grids=[[G,ps],[29,pc]],bound=bound)
    if save:(ROOT/'horizontal-kernel-twining.json').write_text(json.dumps(z,indent=2)+'\n',encoding='ascii')
    print('sectors',len(out),'improved',sum(v['parity_cap']<v['label_dimension_ceiling'] for v in out))
    print([(v['shape'],v['normal'],v['label_dimension_ceiling'],v['parity_cap']) for v in out if v['arity']==9 and v['label_dimension_ceiling']>2])
if __name__=='__main__':run('--save' in sys.argv)
