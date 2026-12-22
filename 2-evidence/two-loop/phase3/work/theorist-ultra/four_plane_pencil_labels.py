"""Uniform crossed four-plane horizontal labels from partial velocity pencils in the four momentum rows."""
from higher_rank_three_ideals import *
from horizontal_schur_subfactors import decompositions
from itertools import product
from A0020_gale_terms import character
@cache
def pieces(nu,k,h):
    g=(0,)*(4-k)+tuple(h+sum(z>=i for z in nu) for i in range(1,k+1))
    x=tuple(a+3-i for i,a in enumerate(g))
    if len(set(x))<4:return []
    degree=sum(a<b for j,b in enumerate(x) for a in x[:j]);g=tuple(a+i-3 for i,a in enumerate(sorted(x,reverse=True)))
    size=sum(g);out=Counter()
    def descend(a,weights):
        if len(a)==1:
            d,c,b=weights;aa=a[0];out[aa+b-c-d,aa+c-b-d]+=1
            return
        for sm in product(*(range(y,x+1) for x,y in zip(a,a[1:]))):descend(sm,weights+(sum(a)-sum(sm),))
    descend(g,());result=[]
    for (a,b),z in out.items():
        if min(a,b)<0:continue
        v=z-out[a+2,b]-out[a,b+2]+out[a+2,b+2];assert v>=0
        if v:result.append((degree,((size+a)//2,(size-a)//2),((size+b)//2,(size-b)//2),v))
    assert sum((l[0]-l[1]+1)*(r[0]-r[1]+1)*m for d,l,r,m in result)==sum(out.values())
    return result
@cache
def sch(n,nu,k):
    h=max(nu,default=0);r=n-1-k;th=tuple(h-a for a in reversed(nu+(0,)*(r-len(nu))) if h>a)
    # Extension of the Schur cokernel over the relative partial velocity flag.
    for t,c in ((3,n-4),(2,min(2*n-6,n-2)),(1,2*n-5),(0,2*n-4)):
        for v in range(max(1,k-t),min(k,4-t)+1):
            cod=c+v*(t-k+v);length=sum(min(a,v) for a in th)
            if cod-length<2:return None
    ans=[]
    for a in product(*(range(min(v,k)+1) for v in th)):
        if any(x<y for x,y in zip(a,a[1:])):continue
        a=tuple(i for i in a if i);i=sum(a)
        for rd,l,r,mul in pieces(a,k,h):
            if rd<=i+1:ans.append((rd-i,l,r,mul,th,a,h%2))
    return ans
@cache
def prepare0(n,j,m,mu,nu,k):
    trs=sch(n,nu,k)
    if trs is None:return None
    ans=[];lo=4-m;hi=16-j-m
    for rd,L,R,coef,th,al,sg in trs:
        w=(hi-R[1],hi-R[0],*mu,lo+L[0],lo+L[1])
        x=tuple(a+n-i-1 for i,a in enumerate(w))
        if len(set(x))!=n:continue
        d=rd+sum(a<b for i,b in enumerate(x) for a in x[:i])
        if d>1:continue
        g=tuple(a+i+1-n for i,a in enumerate(sorted(x,reverse=True)))
        assert sum(g)==4*n;k0,s=standardize(g);ans.append((d,k0,(s+sg)%2,th,al,coef))
    return ans
def run(save):
    inputs=[TRACK/('A0020-'+s+'gale-rank.json') for s in ('','angular-')]
    raw={}
    for p in inputs:
        for n,j,m,mu,nu,prev,L,U,c,t,I in load(p)['rows']:
            if j and U and I:raw[n,j,m,tuple(mu),tuple(nu)]=U
    for tag,n,j,m,mu,nu,prev,D,r,U,t in load(TRACK/'A0022-horizontal.json')['sectors_with_negative_differentials']:
        k=(n,j,m,tuple(mu),tuple(nu))
        if k in raw:raw[k]=min(raw[k],U)
    cases={key:set([(nu,())]+decompositions(nu)) for key in raw for nu in [key[-1]]};keys=set()
    for (n,j,m,mu,nu),pairs in cases.items():
        for a,b in pairs:
            for k in (1,2,3,4):
                for z in prepare0(n,j,m,mu,a,k) or []:keys.add(z[1])
    atlas={(n,m,tuple(sh)):z for n,m,sh,z in load(TRACK/'A0020-gale-characters.json')['shapes']}
    missing=keys-set(atlas);num=len(missing)
    if missing:
        menu={(n,m,mask(n,g)):(n,m,g) for n,m,g in missing}
        inp=''.join(f'{n} {m} {h}\n' for n,m,h in menu)
        proc=native([str(TRACK/'A0020Crossing.exe'),'gale'],cwd=ROOT,input=inp,text=True,capture_output=True,check=True)
        for ln in proc.stdout.splitlines():
            n,m,cy,h,v=ln.split();atlas.setdefault(menu[int(n),int(m),int(h)],{})[cy]=int(v)
    @cache
    def cross(key,sg,th,a,ext):
        n=key[0];v=sum(factorial(n)//zc(c)*b*skew(th,a,c)*skew(ext,(),c)*(-1)**(sg*(n-len(c))) for cy,b in atlas[key].items() for c in [tuple(map(int,cy))]);assert v>=0 and v%factorial(n)==0
        return v//factorial(n)
    @cache
    def get(n,j,m,mu,a,b,k):
        z=prepare0(n,j,m,mu,a,k)
        if z is None:return None
        E=Counter()
        for t,key,sg,th,al,mul in z:E[t]+=mul*cross(key,sg,th,al,b)
        inc=0
        for t in range(min([0,*E.keys()]),0):inc=E[t]-inc;assert inc>=0
        v=E[0]-inc;assert v>=0
        return max(0,v-E[1]),v
    rows=[];summ=defaultdict(lambda:[0,0,0]);freq=Counter()
    for (n,j,m,mu,nu),old in sorted(raw.items()):
        upper=old;lower=0;allb=[]
        for a,b in sorted(cases[n,j,m,mu,nu]):
            for k in (1,2,3,4):
                res=get(n,j,m,mu,a,b,k)
                if res is None:continue
                lo,up=res;upper=min(upper,up)
                if a==nu:lower=max(lower,lo)
                allb.append([a,b,k,lo,up])
        assert lower<=upper,(n,j,m,mu,nu,lower,upper)
        if upper<old:freq[n,j]+=1
        rows.append([n,j,m,mu,nu,old,lower,upper,allb])
    for n,j,m,mu,nu,old,lo,up,bounds in rows:
        s=summ[n,j];s[0]+=old;s[1]+=lo;s[2]+=up
    out=dict(input_sha256={p.name:sha256(p.read_bytes()).hexdigest() for p in [Path(__file__),*inputs,TRACK/'A0022-horizontal.json',ROOT/'horizontal_schur_subfactors.py',TRACK/'A0020_gale_price_rank.py']},new_characters=num,rows=rows,summary=[[n,j,s] for (n,j),s in sorted(summ.items())])
    print('improved',freq,'totals',out['summary'],flush=True)
    if save:(ROOT/'four-plane-pencil-labels.json').write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='ascii')
if __name__=='__main__':run('--save' in sys.argv)
