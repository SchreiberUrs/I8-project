"""Higher order of ordinary three-plane vanishing via a complete intersection on the kernel-line incidence variety."""
from en_kernel_twining import *
from A0020_gale_price_rank import skew
from A0020_gale_chars import mask
from subprocess import run as native
@cache
def induced(n,m,mu,p):
    out=[]
    if n==4:return out
    for i in range(n-1):
        r=p+i-4
        if r<0:continue
        for j in range(r//2+1):
            v=(r-j,j);lo=6-m;hi=14-m
            w=(hi-v[1],hi-v[0],*mu,lo+v[0],lo+v[1])
            shifted=tuple(t+n-1-a for a,t in enumerate(w))
            if len(set(shifted))!=n:continue
            bot=sum(x<y for h,y in enumerate(shifted) for x in shifted[:h]);t=bot+3-i
            if t>1:continue
            g=tuple(x-n+1+a for a,x in enumerate(sorted(shifted,reverse=True)))
            k,sg=standardize(g);sp=(p,)+(1,)*i
            out.append((t,k,sg,sp))
    return out
def solve(save):
    raw=load(TRACK/'A0022-rank-three-syzygies.json')['rows'];sectors=[(n,m,tuple(mu),L,D) for n,m,mu,L,I,S,diag,neg,r,D,*_ in raw]
    wanted={k for n,m,mu,L,D in sectors if D for p in range(1,7) for t,k,sg,sp in induced(n,m,mu,p)};Z={(n,m,tuple(sh)):v for n,m,sh,v in load(TRACK/'A0020-gale-characters.json')['shapes']}
    missing=wanted-set(Z)
    if missing:
        menu={(n,m,mask(n,g)):(n,m,g) for n,m,g in missing}
        inp=''.join(f'{n} {m} {h}\n' for n,m,h in menu)
        P=native([str(TRACK/'A0020Crossing.exe'),'gale'],cwd=ROOT,input=inp,text=True,capture_output=True,check=True)
        for ln in P.stdout.splitlines():
            n,m,cy,h,v=ln.split();Z.setdefault(menu[int(n),int(m),int(h)],{})[cy]=int(v)
    @cache
    def crossing(key,sg,sp):
        n=key[0];val=0
        for cy,v in Z[key].items():
            c=tuple(map(int,cy));val+=factorial(n)//zc(c)*v*(-1)**(sg*(n-len(c)))*skew(sp,(),c)
        assert val>=0 and val%factorial(n)==0
        return val//factorial(n)
    rows=[];tot=Counter()
    for n,m,mu,L,D in sectors:
        upper=L;caps=[];rec=[]
        for p in range(1,7):
            e=Counter()
            if D:
                for t,k,sg,sp in induced(n,m,mu,p):e[t]+=crossing(k,sg,sp)
            inc=0
            for t in range(min([0,*e.keys()]),0):inc=e[t]-inc;assert inc>=0
            val=e[0]-inc;assert val>=0
            upper=min(upper,val);lower=max(0,val-e[1]);assert lower<=upper
            if p==1:assert upper==D,(n,m,mu,upper,D)
            caps.append([lower,upper]);rec.append(sorted(e.items()));tot[n,p]+=upper
        rows.append([n,m,mu,L,caps,rec])
    out=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in (Path(__file__),TRACK/'A0022-rank-three-syzygies.json',TRACK/'A0020-gale-characters.json',TRACK/'A0020Crossing.cs',TRACK/'A0020_gale_price_rank.py')},new_character_shapes=len(missing),rows=rows,totals=[[n,[tot[n,p] for p in range(1,7)]] for n in range(4,10)])
    if save:(ROOT/'higher-rank-three-ideals.json').write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='ascii')
    print('new shapes',len(missing),'totals',out['totals'],flush=True)
if __name__=='__main__':solve('--save' in sys.argv)
